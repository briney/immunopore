"""Assembly and coverage metrics."""

from __future__ import annotations

from pathlib import Path

import polars as pl

from immunopore.models import AssemblyMetrics
from immunopore.utils.external import run_command
from immunopore.utils.io import compute_n50, read_fasta


def run_mosdepth(
    bam_path: Path,
    output_prefix: Path,
    *,
    bed_path: Path | None = None,
    thresholds: list[int] | None = None,
    threads: int = 4,
) -> Path:
    """Run mosdepth for coverage calculation.

    Args:
        bam_path: Path to sorted, indexed BAM.
        output_prefix: Prefix for mosdepth output files.
        bed_path: BED file with target regions.
        thresholds: Coverage thresholds to report.
        threads: Number of threads.

    Returns:
        Path to the mosdepth summary output.
    """
    output_prefix.parent.mkdir(parents=True, exist_ok=True)

    cmd = [
        "mosdepth",
        "--threads",
        str(threads),
    ]
    if bed_path:
        cmd.extend(["--by", str(bed_path)])
    if thresholds:
        cmd.extend(["--thresholds", ",".join(str(t) for t in thresholds)])
    cmd.extend([str(output_prefix), str(bam_path)])

    run_command(cmd)

    return Path(f"{output_prefix}.mosdepth.summary.txt")


def parse_mosdepth_output(summary_path: Path) -> pl.DataFrame:
    """Parse mosdepth summary output to a Polars DataFrame.

    Args:
        summary_path: Path to mosdepth summary file.

    Returns:
        DataFrame with columns: chrom, length, bases, mean, min, max.
    """
    rows: list[dict[str, str | int | float]] = []

    with open(summary_path) as f:
        f.readline()  # skip header line
        for line in f:
            fields = line.strip().split("\t")
            if len(fields) >= 4:
                rows.append(
                    {
                        "chrom": fields[0],
                        "length": int(fields[1]),
                        "bases": int(fields[2]),
                        "mean": float(fields[3]),
                        "min": int(fields[4]) if len(fields) > 4 else 0,
                        "max": int(fields[5]) if len(fields) > 5 else 0,
                    }
                )

    if not rows:
        return pl.DataFrame(
            schema={
                "chrom": pl.Utf8,
                "length": pl.Int64,
                "bases": pl.Int64,
                "mean": pl.Float64,
                "min": pl.Int64,
                "max": pl.Int64,
            }
        )

    return pl.DataFrame(rows)


def compute_assembly_metrics(
    assembly_fasta: Path,
    locus: str,
    expected_length: int,
    *,
    haplotype: int | None = None,
    qv_estimate: float = 0.0,
) -> AssemblyMetrics:
    """Compute assembly quality metrics from a FASTA file.

    Args:
        assembly_fasta: Path to assembly FASTA.
        locus: Locus name.
        expected_length: Expected locus size from reference.
        haplotype: Haplotype number.
        qv_estimate: Pre-computed QV estimate.

    Returns:
        AssemblyMetrics.
    """
    contigs = list(read_fasta(assembly_fasta))
    lengths = [len(seq) for _, seq in contigs]

    total_length = sum(lengths)
    num_contigs = len(lengths)

    # Count gaps (runs of N)
    total_gaps = 0
    total_gap_length = 0
    for _, seq in contigs:
        in_gap = False
        gap_len = 0
        for base in seq:
            if base.upper() == "N":
                if not in_gap:
                    total_gaps += 1
                    in_gap = True
                gap_len += 1
            else:
                if in_gap:
                    total_gap_length += gap_len
                    gap_len = 0
                    in_gap = False
        if in_gap:
            total_gap_length += gap_len

    completeness = total_length / expected_length if expected_length > 0 else 0.0

    return AssemblyMetrics(
        locus=locus,
        haplotype=haplotype,
        num_contigs=num_contigs,
        total_length=total_length,
        expected_length=expected_length,
        completeness=min(completeness, 2.0),  # Cap at 200%
        n50=compute_n50(lengths),
        largest_contig=max(lengths) if lengths else 0,
        num_gaps=total_gaps,
        total_gap_length=total_gap_length,
        qv_estimate=qv_estimate,
    )
