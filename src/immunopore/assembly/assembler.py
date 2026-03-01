"""Per-locus assembly orchestration with Flye and Hifiasm."""

from __future__ import annotations

from pathlib import Path
from typing import Literal

from immunopore.models import AssemblyResult
from immunopore.utils.external import run_command
from immunopore.utils.io import compute_n50, read_fasta


def assemble_locus_flye(
    reads: Path,
    output_dir: Path,
    *,
    genome_size: str = "1m",
    read_type: Literal["nano-raw", "nano-hq", "nano-corr"] = "nano-hq",
    threads: int = 8,
    min_overlap: int = 3000,
) -> AssemblyResult:
    """Assemble a locus using Flye.

    Args:
        reads: Path to input FASTQ for this locus/haplotype.
        output_dir: Directory for Flye output.
        genome_size: Estimated genome size.
        read_type: Flye read type flag.
        threads: Number of threads.
        min_overlap: Minimum overlap length.

    Returns:
        AssemblyResult with contig statistics.
    """
    output_dir.mkdir(parents=True, exist_ok=True)

    run_command(
        [
            "flye",
            f"--{read_type}",
            str(reads),
            "--out-dir",
            str(output_dir),
            "--genome-size",
            genome_size,
            "--threads",
            str(threads),
            "--min-overlap",
            str(min_overlap),
        ]
    )

    contigs_path = output_dir / "assembly.fasta"
    if not contigs_path.exists():
        return AssemblyResult(
            locus="unknown",
            contigs_fasta=None,
            num_contigs=0,
            assembler="flye",
        )

    # Parse assembly stats
    contig_lengths = [len(seq) for _, seq in read_fasta(contigs_path)]

    return AssemblyResult(
        locus="unknown",
        contigs_fasta=contigs_path,
        num_contigs=len(contig_lengths),
        total_length=sum(contig_lengths),
        n50=compute_n50(contig_lengths),
        assembler="flye",
    )


def assemble_locus_hifiasm(
    reads: Path,
    output_dir: Path,
    *,
    threads: int = 8,
    prefix: str = "asm",
) -> AssemblyResult:
    """Assemble a locus using Hifiasm (for duplex reads).

    Args:
        reads: Path to input FASTQ.
        output_dir: Directory for hifiasm output.
        threads: Number of threads.
        prefix: Output prefix.

    Returns:
        AssemblyResult with contig statistics.
    """
    output_dir.mkdir(parents=True, exist_ok=True)

    run_command(
        [
            "hifiasm",
            "-o",
            str(output_dir / prefix),
            "--ont",
            str(reads),
            "-t",
            str(threads),
        ]
    )

    # Convert primary GFA to FASTA
    gfa_path = output_dir / f"{prefix}.bp.p_ctg.gfa"
    contigs_path = output_dir / "assembly.fasta"

    if gfa_path.exists():
        _gfa_to_fasta(gfa_path, contigs_path)
    else:
        return AssemblyResult(
            locus="unknown",
            contigs_fasta=None,
            num_contigs=0,
            assembler="hifiasm",
        )

    contig_lengths = [len(seq) for _, seq in read_fasta(contigs_path)]

    return AssemblyResult(
        locus="unknown",
        contigs_fasta=contigs_path,
        num_contigs=len(contig_lengths),
        total_length=sum(contig_lengths),
        n50=compute_n50(contig_lengths),
        assembler="hifiasm",
    )


def _gfa_to_fasta(gfa_path: Path, fasta_path: Path) -> None:
    """Convert a GFA file to FASTA (extract S-lines)."""
    from immunopore.utils.io import write_fasta

    records: list[tuple[str, str]] = []
    with open(gfa_path) as f:
        for line in f:
            if line.startswith("S\t"):
                parts = line.strip().split("\t")
                if len(parts) >= 3:
                    records.append((parts[1], parts[2]))
    write_fasta(records, fasta_path)


def assemble_all_loci(
    locus_reads: dict[str, Path],
    output_dir: Path,
    *,
    assembler: str = "flye",
    genome_sizes: dict[str, str] | None = None,
    read_type: str = "nano-hq",
    threads: int = 8,
    min_overlap: int = 3000,
) -> dict[str, AssemblyResult]:
    """Assemble all loci.

    Args:
        locus_reads: Dict mapping locus name to FASTQ path.
        output_dir: Base output directory.
        assembler: Assembler to use (flye or hifiasm).
        genome_sizes: Dict mapping locus name to estimated genome size.
        read_type: Flye read type.
        threads: Number of threads per assembly.
        min_overlap: Minimum overlap for Flye.

    Returns:
        Dict mapping locus name to AssemblyResult.
    """
    results: dict[str, AssemblyResult] = {}
    default_sizes = genome_sizes or {}

    for locus_name, reads_path in locus_reads.items():
        locus_dir = output_dir / locus_name
        gsize = default_sizes.get(locus_name, "1m")

        if assembler == "hifiasm":
            result = assemble_locus_hifiasm(reads_path, locus_dir, threads=threads)
        else:
            result = assemble_locus_flye(
                reads_path,
                locus_dir,
                genome_size=gsize,
                read_type=read_type,  # type: ignore[arg-type]
                threads=threads,
                min_overlap=min_overlap,
            )

        result.locus = locus_name
        results[locus_name] = result

    return results
