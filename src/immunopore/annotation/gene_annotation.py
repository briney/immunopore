"""General gene annotation via Liftoff."""

from __future__ import annotations

from pathlib import Path

import polars as pl

from immunopore.utils.external import run_command


def run_liftoff(
    assembly: Path,
    reference: Path,
    annotation_gff: Path,
    output_gff: Path,
    *,
    threads: int = 4,
) -> Path:
    """Run Liftoff to transfer gene models onto an assembly.

    Args:
        assembly: Path to assembled contigs FASTA.
        reference: Path to reference genome FASTA.
        annotation_gff: Path to reference GFF3 annotations (e.g., GENCODE).
        output_gff: Path to write lifted annotations.
        threads: Number of threads.

    Returns:
        Path to the output GFF3.
    """
    output_gff.parent.mkdir(parents=True, exist_ok=True)
    unmapped = output_gff.parent / "unmapped.txt"

    run_command(
        [
            "liftoff",
            "-g",
            str(annotation_gff),
            "-o",
            str(output_gff),
            "-u",
            str(unmapped),
            "-p",
            str(threads),
            str(assembly),
            str(reference),
        ]
    )

    return output_gff


def parse_liftoff_gff(gff_path: Path) -> pl.DataFrame:
    """Parse a Liftoff GFF3 output into a Polars DataFrame.

    Args:
        gff_path: Path to GFF3 file.

    Returns:
        DataFrame with columns: seqid, source, type, start, end, score, strand, phase, attributes.
    """
    rows: list[dict[str, str | int | float | None]] = []

    with open(gff_path) as f:
        for line in f:
            if line.startswith("#") or not line.strip():
                continue
            fields = line.strip().split("\t")
            if len(fields) < 9:
                continue

            # Parse attributes to extract gene_name and gene_id
            attrs = _parse_gff_attributes(fields[8])

            rows.append(
                {
                    "seqid": fields[0],
                    "source": fields[1],
                    "feature_type": fields[2],
                    "start": int(fields[3]),
                    "end": int(fields[4]),
                    "score": float(fields[5]) if fields[5] != "." else None,
                    "strand": fields[6],
                    "phase": fields[7] if fields[7] != "." else None,
                    "gene_name": attrs.get("gene_name", ""),
                    "gene_id": attrs.get("gene_id", attrs.get("ID", "")),
                    "gene_type": attrs.get("gene_type", attrs.get("biotype", "")),
                }
            )

    if not rows:
        return pl.DataFrame(
            schema={
                "seqid": pl.Utf8,
                "source": pl.Utf8,
                "feature_type": pl.Utf8,
                "start": pl.Int64,
                "end": pl.Int64,
                "score": pl.Float64,
                "strand": pl.Utf8,
                "phase": pl.Utf8,
                "gene_name": pl.Utf8,
                "gene_id": pl.Utf8,
                "gene_type": pl.Utf8,
            }
        )

    return pl.DataFrame(rows)


def _parse_gff_attributes(attr_string: str) -> dict[str, str]:
    """Parse GFF3 attribute string into a dict."""
    attrs: dict[str, str] = {}
    for item in attr_string.split(";"):
        item = item.strip()
        if "=" in item:
            key, value = item.split("=", 1)
            attrs[key] = value
    return attrs
