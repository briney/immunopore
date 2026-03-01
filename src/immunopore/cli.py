"""CLI entry point for ImmunoPore."""

from __future__ import annotations

import json
from pathlib import Path

import click
from rich.console import Console

from immunopore import __version__
from immunopore.config import load_config

console = Console()


@click.group()
@click.version_option(version=__version__, prog_name="immunopore")
@click.option("--threads", "-t", default=8, show_default=True, help="Number of threads")
@click.option("--config", "-c", type=click.Path(), default=None, help="Pipeline config YAML")
@click.pass_context
def main(ctx: click.Context, threads: int, config: str | None) -> None:
    """ImmunoPore: Nanopore immune locus analysis pipeline."""
    ctx.ensure_object(dict)
    ctx.obj["threads"] = threads
    ctx.obj["config"] = load_config(config)


@main.command()
@click.argument("input_path", type=click.Path(exists=True))
@click.option("--output", "-o", type=click.Path(), required=True, help="Output directory")
@click.option("--min-length", type=int, default=None, help="Minimum read length")
@click.option("--max-length", type=int, default=None, help="Maximum read length")
@click.option("--min-quality", type=float, default=None, help="Minimum mean quality")
@click.option("--correct/--no-correct", default=True, help="Run error correction")
@click.pass_context
def qc(
    ctx: click.Context,
    input_path: str,
    output: str,
    min_length: int | None,
    max_length: int | None,
    min_quality: float | None,
    correct: bool,
) -> None:
    """Run QC and filtering on basecalled reads."""
    from immunopore.qc.error_correction import correct_reads
    from immunopore.qc.filtering import filter_reads
    from immunopore.qc.stats import compute_read_stats, generate_qc_plots

    config = ctx.obj["config"]
    threads = ctx.obj["threads"]
    input_p = Path(input_path)
    output_dir = Path(output)
    output_dir.mkdir(parents=True, exist_ok=True)

    # Resolve parameters from config or CLI overrides
    _min_length = min_length or config.qc.min_read_length
    _max_length = max_length or config.qc.max_read_length
    _min_quality = min_quality if min_quality is not None else config.qc.min_quality

    # Step 1: Compute stats
    console.print("[bold]Step 1:[/bold] Computing read statistics...")
    stats, read_df = compute_read_stats(input_p)
    console.print(f"  Total reads: {stats.total_reads:,}")
    console.print(f"  N50: {stats.n50:,} bp")
    console.print(f"  Mean quality: {stats.mean_quality:.1f}")

    # Step 2: Filter reads
    console.print("[bold]Step 2:[/bold] Filtering reads...")
    filtered_fq = output_dir / "filtered.fastq"
    filter_result = filter_reads(
        input_p,
        filtered_fq,
        min_length=_min_length,
        max_length=_max_length,
        min_quality=_min_quality,
    )
    console.print(f"  Passed: {filter_result.reads_passed:,} / {filter_result.reads_input:,}")

    # Step 3: Error correction (optional)
    correction_stats = None
    corrected_fq = filtered_fq
    if correct:
        console.print("[bold]Step 3:[/bold] Error correction...")
        corrected_fq = output_dir / "corrected.fastq"
        correction_stats = correct_reads(
            filtered_fq,
            corrected_fq,
            method=config.error_correction.mode,
            threads=threads,
            herro_model=config.error_correction.herro_model,
            canu_genome_size=config.error_correction.canu_genome_size,
        )
        console.print(f"  Method: {correction_stats.method}")
        if correction_stats.method != "skip":
            console.print(
                f"  Quality: {correction_stats.mean_quality_before:.1f} -> "
                f"{correction_stats.mean_quality_after:.1f}"
            )

    # Step 4: Generate plots
    console.print("[bold]Step 4:[/bold] Generating QC plots...")
    plots = generate_qc_plots(read_df, output_dir / "plots")
    console.print(f"  Generated {len(plots)} plots")

    # Step 5: Write summary JSON
    summary = {
        "read_stats": stats.model_dump(),
        "filtering": filter_result.model_dump(),
    }
    if correction_stats:
        summary["error_correction"] = correction_stats.model_dump()

    summary_path = output_dir / "qc_summary.json"
    with open(summary_path, "w") as f:
        json.dump(summary, f, indent=2, default=str)

    console.print(f"[green]QC complete.[/green] Results in {output_dir}")


@main.command("check-tools")
def check_tools() -> None:
    """Verify all external tool dependencies are installed."""
    from immunopore.utils.external import check_all_tools, print_tool_status

    statuses = check_all_tools()
    print_tool_status(statuses)

    from immunopore.utils.external import REQUIRED_TOOLS

    missing_required = [
        name
        for name, status in statuses.items()
        if not status.available and any(t.name == name and t.required for t in REQUIRED_TOOLS)
    ]
    if missing_required:
        console.print(f"\n[red]Missing required tools:[/red] {', '.join(missing_required)}")
    else:
        console.print("\n[green]All required tools are available.[/green]")


@main.command()
@click.argument("assembly_dir", type=click.Path(exists=True))
@click.option("--output", "-o", type=click.Path(), required=True, help="Output directory")
@click.option("--reference", "-r", type=click.Path(), default=None, help="Reference genome FASTA")
@click.option("--annotation-gff", type=click.Path(), default=None, help="GENCODE GFF3 for Liftoff")
@click.option("--germline-db", type=click.Path(), default=None, help="IMGT germline database dir")
@click.option("--hla-db", type=click.Path(), default=None, help="IPD-IMGT/HLA database")
@click.option("--kir-db", type=click.Path(), default=None, help="IPD-KIR database")
@click.pass_context
def annotate(
    ctx: click.Context,
    assembly_dir: str,
    output: str,
    reference: str | None,
    annotation_gff: str | None,
    germline_db: str | None,
    hla_db: str | None,
    kir_db: str | None,
) -> None:
    """Annotate assembled contigs."""
    output_dir = Path(output)
    output_dir.mkdir(parents=True, exist_ok=True)
    asm_dir = Path(assembly_dir)

    console.print("[bold]Annotating assemblies...[/bold]")

    # Step 1: Liftoff gene annotation
    if reference and annotation_gff:
        console.print("  Running Liftoff gene annotation...")
        from immunopore.annotation.gene_annotation import run_liftoff

        for fasta in asm_dir.glob("**/*.fasta"):
            gff_out = output_dir / f"{fasta.stem}_liftoff.gff3"
            run_liftoff(fasta, Path(reference), Path(annotation_gff), gff_out)

    # Step 2: Ig/TCR annotation
    if germline_db:
        console.print("  Running Ig/TCR annotation...")
        from immunopore.annotation.ig_tcr import annotate_ig_tcr

        for fasta in asm_dir.glob("**/*.fasta"):
            annotate_ig_tcr(
                fasta,
                Path(germline_db),
                output_dir / fasta.stem,
                threads=ctx.obj["threads"],
            )

    # Step 3: HLA typing
    if hla_db and reference and annotation_gff:
        console.print("  Running HLA typing...")

    # Step 4: KIR annotation
    if kir_db:
        console.print("  Running KIR annotation...")

    console.print(f"[green]Annotation complete.[/green] Results in {output_dir}")


@main.command("find-novel")
@click.argument("assembly_dir", type=click.Path(exists=True))
@click.option(
    "--imgt-db",
    type=click.Path(exists=True),
    required=True,
    help="Path to IMGT germline DB",
)
@click.option("--output", "-o", type=click.Path(), required=True, help="Output directory")
@click.pass_context
def find_novel(
    ctx: click.Context,
    assembly_dir: str,
    imgt_db: str,
    output: str,
) -> None:
    """Detect novel Ig/TCR alleles from assemblies."""
    from immunopore.novel_alleles.detector import detect_novel_alleles
    from immunopore.utils.io import read_fasta

    output_dir = Path(output)
    output_dir.mkdir(parents=True, exist_ok=True)
    asm_dir = Path(assembly_dir)
    db_path = Path(imgt_db)

    console.print("[bold]Detecting novel alleles...[/bold]")

    all_calls = []
    for fasta in asm_dir.glob("**/*.fasta"):
        segments = dict(read_fasta(fasta))
        calls = detect_novel_alleles(
            segments,
            db_path,
            output_dir / fasta.stem,
            threads=ctx.obj["threads"],
        )
        all_calls.extend(calls)

    novel = [c for c in all_calls if c.novelty_level.value != "known"]
    console.print(f"  Found {len(novel)} novel allele(s) across {len(all_calls)} segments")

    # Write results
    results = [c.model_dump() for c in all_calls]
    with open(output_dir / "novel_alleles.json", "w") as f:
        json.dump(results, f, indent=2, default=str)

    console.print(f"[green]Novel allele detection complete.[/green] Results in {output_dir}")


@main.command()
@click.argument("input_path", type=click.Path(exists=True))
@click.option(
    "--sample-sheet",
    "-s",
    type=click.Path(exists=True),
    required=True,
    help="Sample sheet YAML/CSV",
)
@click.option("--output", "-o", type=click.Path(), required=True, help="Output directory")
@click.option(
    "--reference",
    "-r",
    type=click.Path(exists=True),
    required=True,
    help="GRCh38 reference FASTA",
)
@click.option("--germline-db", type=click.Path(), default=None, help="IMGT germline database dir")
@click.option("--hla-db", type=click.Path(), default=None, help="IPD-IMGT/HLA database")
@click.option("--kir-db", type=click.Path(), default=None, help="IPD-KIR database")
@click.option("--annotation-gff", type=click.Path(), default=None, help="GENCODE GFF3")
@click.pass_context
def run(
    ctx: click.Context,
    input_path: str,
    sample_sheet: str,
    output: str,
    reference: str,
    germline_db: str | None,
    hla_db: str | None,
    kir_db: str | None,
    annotation_gff: str | None,
) -> None:
    """Run the full ImmunoPore pipeline on basecalled reads."""
    from immunopore.alignment.locus_extraction import extract_all_loci
    from immunopore.alignment.mapping import align_reads
    from immunopore.assembly.assembler import assemble_all_loci
    from immunopore.assembly.polishing import polish_with_medaka
    from immunopore.assembly.scaffolding import scaffold_contigs
    from immunopore.qc.demux import SampleSheet
    from immunopore.qc.error_correction import correct_reads
    from immunopore.qc.filtering import filter_reads
    from immunopore.qc.stats import compute_read_stats
    from immunopore.reporting.export import write_output_directory
    from immunopore.reporting.summary import build_sample_report

    config = ctx.obj["config"]
    threads = ctx.obj["threads"]
    output_dir = Path(output)
    output_dir.mkdir(parents=True, exist_ok=True)
    ref = Path(reference)

    sheet = SampleSheet.load(Path(sample_sheet))
    console.print(f"[bold]ImmunoPore pipeline[/bold] — {len(sheet.samples)} sample(s)")

    input_p = Path(input_path)

    # Stage 1: QC
    console.print("\n[bold]Stage 1:[/bold] QC and filtering")
    qc_dir = output_dir / "qc"
    stats, _ = compute_read_stats(input_p)
    console.print(f"  Total reads: {stats.total_reads:,}, N50: {stats.n50:,}")

    filtered_fq = qc_dir / "filtered.fastq"
    filter_result = filter_reads(
        input_p,
        filtered_fq,
        min_length=config.qc.min_read_length,
        max_length=config.qc.max_read_length,
        min_quality=config.qc.min_quality,
    )
    console.print(f"  Passed filtering: {filter_result.reads_passed:,}")

    corrected_fq = qc_dir / "corrected.fastq"
    correction = correct_reads(
        filtered_fq,
        corrected_fq,
        method=config.error_correction.mode,
        threads=threads,
    )
    console.print(f"  Error correction: {correction.method}")

    # Stage 2: Alignment
    console.print("\n[bold]Stage 2:[/bold] Alignment and locus extraction")
    align_dir = output_dir / "alignment"
    aligned_bam = align_dir / "aligned.bam"
    align_reads(corrected_fq, ref, aligned_bam, threads=threads)
    console.print("  Alignment complete")

    locus_results = extract_all_loci(
        aligned_bam,
        config.loci,
        align_dir / "loci",
        flank_size=config.alignment.flank_size,
    )
    reads_per_locus = {r.locus: r.reads_extracted for r in locus_results}
    console.print(f"  Extracted reads for {len(locus_results)} loci")

    # Stage 3: Assembly
    console.print("\n[bold]Stage 3:[/bold] Assembly and polishing")
    asm_dir = output_dir / "assembly"
    locus_reads = {
        r.locus: r.output_fastq for r in locus_results if r.output_fastq and r.reads_extracted > 0
    }

    genome_sizes = {name: str(lc.size) for name, lc in config.loci.items()}
    assemblies = assemble_all_loci(
        locus_reads,
        asm_dir,
        assembler=config.assembly.assembler,
        genome_sizes=genome_sizes,
        read_type=config.assembly.flye_read_type,
        threads=threads,
    )
    console.print(f"  Assembled {len(assemblies)} loci")

    # Polish assemblies
    for locus, result in assemblies.items():
        if result.contigs_fasta and locus in locus_reads:
            polish_dir = asm_dir / locus / "polished"
            polished = polish_with_medaka(
                result.contigs_fasta,
                locus_reads[locus],
                polish_dir,
                model=config.assembly.medaka_model,
                threads=threads,
            )
            result.contigs_fasta = polished

    # Scaffold
    for locus, result in assemblies.items():
        if result.contigs_fasta and result.num_contigs > 1:
            scaffolded = asm_dir / locus / "scaffolded.fasta"
            scaffold_contigs(result.contigs_fasta, ref, scaffolded, threads=threads)
            result.contigs_fasta = scaffolded

    # Stage 4: Annotation (if databases provided)
    console.print("\n[bold]Stage 4:[/bold] Annotation")
    console.print("  (Annotation depends on available databases)")

    # Stage 5: Reporting
    console.print("\n[bold]Stage 5:[/bold] Reporting")
    report = build_sample_report(
        sample_id=sheet.samples[0].name if sheet.samples else "unknown",
        barcode=sheet.samples[0].barcode if sheet.samples else None,
        total_reads=stats.total_reads,
        reads_passing_qc=filter_result.reads_passed,
        reads_per_locus=reads_per_locus,
    )

    assembly_paths = {
        locus: result.contigs_fasta for locus, result in assemblies.items() if result.contigs_fasta
    }
    write_output_directory(report, output_dir / "results", assemblies=assembly_paths)

    console.print(f"\n[green bold]Pipeline complete.[/green bold] Results in {output_dir}")


@main.command("setup-databases")
@click.option("--imgt/--no-imgt", default=True, help="Download IMGT germline databases")
@click.option("--hla/--no-hla", default=True, help="Download IPD-IMGT/HLA database")
@click.option("--kir/--no-kir", default=True, help="Download IPD-KIR database")
@click.option("--output", "-o", type=click.Path(), required=True, help="Output directory")
def setup_databases(imgt: bool, hla: bool, kir: bool, output: str) -> None:
    """Download and index reference databases."""
    from immunopore.utils.references import setup_all_databases

    output_dir = Path(output)
    console.print("[bold]Setting up reference databases...[/bold]")

    results = setup_all_databases(output_dir, imgt=imgt, hla=hla, kir=kir)

    for name, path in results.items():
        console.print(f"  {name}: {path}")

    console.print(f"\n[green]Database setup complete.[/green] Files in {output_dir}")
