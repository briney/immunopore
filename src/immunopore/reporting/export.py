"""Output export formatters (TSV, JSON, HTML)."""

from __future__ import annotations

from pathlib import Path

from immunopore.models import GeneSegmentAnnotation, NovelAlleleCall, SampleReport


def export_airr_tsv(
    gene_segments: list[GeneSegmentAnnotation],
    output_path: Path,
) -> Path:
    """Export gene segments in AIRR Schema v1.4 compliant TSV format.

    Args:
        gene_segments: List of gene segment annotations.
        output_path: Path to write TSV.

    Returns:
        Path to the output file.
    """
    output_path.parent.mkdir(parents=True, exist_ok=True)

    # AIRR Schema columns for germline gene table
    header = [
        "gene_label",
        "allele_label",
        "segment_type",
        "functional_class",
        "start",
        "end",
        "strand",
        "identity",
    ]

    lines = ["\t".join(header) + "\n"]
    for seg in gene_segments:
        line = "\t".join(
            [
                seg.gene,
                seg.allele,
                seg.segment_type,
                seg.functional_class,
                str(seg.start),
                str(seg.end),
                seg.strand,
                f"{seg.identity_to_imgt:.2f}",
            ]
        )
        lines.append(line + "\n")

    output_path.write_text("".join(lines))
    return output_path


def export_novel_alleles_tsv(
    novel_alleles: list[NovelAlleleCall],
    output_path: Path,
) -> Path:
    """Export novel allele calls with evidence.

    Args:
        novel_alleles: List of novel allele calls.
        output_path: Path to write TSV.

    Returns:
        Path to the output file.
    """
    output_path.parent.mkdir(parents=True, exist_ok=True)

    header = [
        "gene",
        "closest_imgt_allele",
        "novelty_level",
        "variants",
        "confidence_score",
        "functional_class",
        "supporting_reads",
        "provisional_name",
    ]

    lines = ["\t".join(header) + "\n"]
    for call in novel_alleles:
        variant_str = ";".join(f"{v.position}{v.ref}>{v.alt}" for v in call.variants)
        line = "\t".join(
            [
                call.gene,
                call.closest_imgt_allele,
                call.novelty_level.value,
                variant_str,
                f"{call.confidence_score:.4f}",
                call.functional_class,
                str(call.supporting_reads),
                call.provisional_name,
            ]
        )
        lines.append(line + "\n")

    output_path.write_text("".join(lines))
    return output_path


def export_full_json(
    report: SampleReport,
    output_path: Path,
) -> Path:
    """Export full SampleReport as JSON via Pydantic serialization.

    Args:
        report: SampleReport to export.
        output_path: Path to write JSON.

    Returns:
        Path to the output file.
    """
    output_path.parent.mkdir(parents=True, exist_ok=True)
    output_path.write_text(report.model_dump_json(indent=2))
    return output_path


def write_output_directory(
    report: SampleReport,
    output_dir: Path,
    *,
    assemblies: dict[str, Path] | None = None,
    gff_files: dict[str, Path] | None = None,
) -> Path:
    """Write the complete per-sample output directory structure.

    Creates:
        {sample_id}/
            report.html
            report.json
            alleles.tsv
            novel_alleles.tsv
            assembly/
                {locus}.fasta
                {locus}.gff3

    Args:
        report: SampleReport.
        output_dir: Base output directory.
        assemblies: Dict mapping locus name to assembly FASTA path.
        gff_files: Dict mapping locus name to GFF3 path.

    Returns:
        Path to the sample output directory.
    """
    from immunopore.reporting.summary import generate_html_report

    sample_dir = output_dir / report.sample_id
    sample_dir.mkdir(parents=True, exist_ok=True)

    # HTML report
    generate_html_report(report, sample_dir / "report.html")

    # JSON report
    export_full_json(report, sample_dir / "report.json")

    # AIRR TSV
    export_airr_tsv(report.gene_segments, sample_dir / "alleles.tsv")

    # Novel alleles TSV
    export_novel_alleles_tsv(report.novel_alleles, sample_dir / "novel_alleles.tsv")

    # Per-locus assembly files
    asm_dir = sample_dir / "assembly"
    asm_dir.mkdir(exist_ok=True)

    if assemblies:
        import shutil

        for locus, asm_path in assemblies.items():
            if asm_path.exists():
                shutil.copy2(asm_path, asm_dir / f"{locus}.fasta")

    if gff_files:
        import shutil

        for locus, gff_path in gff_files.items():
            if gff_path.exists():
                shutil.copy2(gff_path, asm_dir / f"{locus}.gff3")

    return sample_dir
