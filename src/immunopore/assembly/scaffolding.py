"""Reference-guided scaffolding of assembled contigs."""

from __future__ import annotations

from pathlib import Path

import polars as pl

from immunopore.alignment.mapping import align_contigs_to_reference
from immunopore.utils.io import parse_paf, read_fasta, write_fasta


def order_contigs_from_paf(paf_df: pl.DataFrame) -> list[dict[str, str | int | bool]]:
    """Order and orient contigs based on PAF alignment to reference.

    Args:
        paf_df: Polars DataFrame from parse_paf().

    Returns:
        List of dicts with contig ordering information, sorted by target position.
        Each dict has: name, target_start, target_end, strand, inverted.
    """
    if paf_df.is_empty():
        return []

    # For each contig, take the alignment with highest mapping quality
    best = (
        paf_df.sort("mapping_quality", descending=True)
        .group_by("query_name")
        .first()
        .sort("target_start")
    )

    ordered: list[dict[str, str | int | bool]] = []
    for row in best.iter_rows(named=True):
        ordered.append(
            {
                "name": row["query_name"],
                "target_start": row["target_start"],
                "target_end": row["target_end"],
                "strand": row["strand"],
                "inverted": row["strand"] == "-",
            }
        )

    return ordered


def _reverse_complement(seq: str) -> str:
    """Compute reverse complement of a DNA sequence."""
    complement = str.maketrans("ACGTacgt", "TGCAtgca")
    return seq.translate(complement)[::-1]


def scaffold_contigs(
    contigs: Path,
    reference: Path,
    output_fasta: Path,
    *,
    gap_size: int = 100,
    threads: int = 4,
) -> Path:
    """Scaffold contigs using reference-guided ordering.

    Aligns contigs to reference, orders/orients them, inserts N-gaps,
    and writes a scaffolded FASTA.

    Args:
        contigs: Path to assembled contigs FASTA.
        reference: Path to reference genome FASTA.
        output_fasta: Path to write scaffolded FASTA.
        gap_size: Default gap size (Ns) between contigs.
        threads: Number of threads for minimap2.

    Returns:
        Path to the scaffolded FASTA.
    """
    output_fasta.parent.mkdir(parents=True, exist_ok=True)

    # Align contigs to reference
    paf_path = output_fasta.parent / "scaffold_alignment.paf"
    align_contigs_to_reference(contigs, reference, paf_path, threads=threads)

    paf_df = parse_paf(paf_path)

    # Read all contigs
    contig_seqs = dict(read_fasta(contigs))

    if paf_df.is_empty():
        # No alignments, just output contigs as-is
        write_fasta(list(contig_seqs.items()), output_fasta)
        return output_fasta

    # Order contigs
    ordering = order_contigs_from_paf(paf_df)

    # Build scaffold
    scaffold_parts: list[str] = []
    anchored_names: set[str] = set()

    for i, entry in enumerate(ordering):
        name = str(entry["name"])
        seq = contig_seqs.get(name, "")
        if not seq:
            continue

        if entry["inverted"]:
            seq = _reverse_complement(seq)

        if i > 0:
            # Estimate gap from reference coordinates
            prev_end = int(ordering[i - 1]["target_end"])
            curr_start = int(entry["target_start"])
            estimated_gap = max(gap_size, curr_start - prev_end)
            # Cap gap size to avoid enormous gaps
            estimated_gap = min(estimated_gap, 10000)
            scaffold_parts.append("N" * estimated_gap)

        scaffold_parts.append(seq)
        anchored_names.add(name)

    # Add unanchored contigs at the end
    unanchored: list[tuple[str, str]] = []
    for name, seq in contig_seqs.items():
        if name not in anchored_names:
            unanchored.append((name, seq))

    # Write output
    records: list[tuple[str, str]] = []
    if scaffold_parts:
        records.append(("scaffold_1", "".join(scaffold_parts)))
    for name, seq in unanchored:
        records.append((f"unplaced_{name}", seq))

    write_fasta(records, output_fasta)

    return output_fasta
