"""Read-level QC statistics."""

from __future__ import annotations

from pathlib import Path

import plotly.graph_objects as go
import polars as pl

from immunopore.models import ReadStats
from immunopore.utils.io import compute_n50, compute_n90, mean_phred, read_fastq


def compute_read_stats(input_path: Path) -> tuple[ReadStats, pl.DataFrame]:
    """Compute read-level QC statistics from a FASTQ/BAM file.

    Args:
        input_path: Path to FASTQ, FASTQ.GZ, or unaligned BAM.

    Returns:
        Tuple of (ReadStats summary, per-read DataFrame).
    """
    read_ids: list[str] = []
    lengths: list[int] = []
    qualities: list[float] = []

    for read_id, seq, qual in read_fastq(input_path):
        read_ids.append(read_id)
        lengths.append(len(seq))
        qualities.append(mean_phred(qual))

    if not lengths:
        empty_stats = ReadStats(
            total_reads=0,
            total_bases=0,
            n50=0,
            n90=0,
            mean_length=0.0,
            median_length=0.0,
            mean_quality=0.0,
            median_quality=0.0,
        )
        empty_df = pl.DataFrame({"read_id": [], "length": [], "mean_quality": []})
        return empty_stats, empty_df

    df = pl.DataFrame(
        {
            "read_id": read_ids,
            "length": lengths,
            "mean_quality": qualities,
        }
    )

    stats = ReadStats(
        total_reads=len(lengths),
        total_bases=sum(lengths),
        n50=compute_n50(lengths),
        n90=compute_n90(lengths),
        mean_length=sum(lengths) / len(lengths),
        median_length=float(sorted(lengths)[len(lengths) // 2]),
        mean_quality=sum(qualities) / len(qualities),
        median_quality=float(sorted(qualities)[len(qualities) // 2]),
    )

    return stats, df


def generate_qc_plots(df: pl.DataFrame, output_dir: Path) -> list[Path]:
    """Generate QC plots from per-read metrics.

    Args:
        df: Per-read DataFrame with 'length' and 'mean_quality' columns.
        output_dir: Directory to write HTML plots.

    Returns:
        List of generated plot file paths.
    """
    output_dir.mkdir(parents=True, exist_ok=True)
    plots: list[Path] = []

    # Length histogram
    fig = go.Figure(data=[go.Histogram(x=df["length"].to_list(), nbinsx=50)])
    fig.update_layout(
        title="Read Length Distribution",
        xaxis_title="Length (bp)",
        yaxis_title="Count",
    )
    length_path = output_dir / "length_distribution.html"
    fig.write_html(str(length_path))
    plots.append(length_path)

    # Quality distribution
    fig = go.Figure(data=[go.Histogram(x=df["mean_quality"].to_list(), nbinsx=50)])
    fig.update_layout(
        title="Read Quality Distribution",
        xaxis_title="Mean Phred Quality",
        yaxis_title="Count",
    )
    qual_path = output_dir / "quality_distribution.html"
    fig.write_html(str(qual_path))
    plots.append(qual_path)

    # Length vs Quality scatter
    fig = go.Figure(
        data=[
            go.Scattergl(
                x=df["length"].to_list(),
                y=df["mean_quality"].to_list(),
                mode="markers",
                marker={"size": 2, "opacity": 0.5},
            )
        ]
    )
    fig.update_layout(
        title="Read Length vs Quality",
        xaxis_title="Length (bp)",
        yaxis_title="Mean Phred Quality",
    )
    scatter_path = output_dir / "length_vs_quality.html"
    fig.write_html(str(scatter_path))
    plots.append(scatter_path)

    return plots
