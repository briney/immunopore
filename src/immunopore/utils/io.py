"""I/O helpers for FASTQ, BAM, FASTA files."""

from __future__ import annotations

import gzip
from collections.abc import Iterator
from pathlib import Path
from typing import TYPE_CHECKING

import polars as pl

if TYPE_CHECKING:
    import pysam


def _is_gzipped(path: Path) -> bool:
    """Check if a file is gzip-compressed by magic bytes."""
    with open(path, "rb") as f:
        return f.read(2) == b"\x1f\x8b"


def read_fastq(
    path: Path,
) -> Iterator[tuple[str, str, str]]:
    """Read FASTQ records from .fastq, .fastq.gz, or unaligned BAM.

    Yields:
        Tuples of (read_id, sequence, quality_string).
    """
    suffix = path.suffix.lower()
    suffixes = [s.lower() for s in path.suffixes]

    # Unaligned BAM
    if suffix == ".bam":
        yield from _read_bam_as_fastq(path)
        return

    # FASTQ (plain or gzipped)
    if ".gz" in suffixes:
        opener = gzip.open(path, "rt")
    else:
        opener = open(path)

    with opener as f:
        while True:
            header = f.readline().strip()
            if not header:
                break
            seq = f.readline().strip()
            f.readline()  # + line
            qual = f.readline().strip()
            read_id = header.lstrip("@").split()[0]
            yield read_id, seq, qual


def _read_bam_as_fastq(path: Path) -> Iterator[tuple[str, str, str]]:
    """Read unaligned BAM as FASTQ records."""
    import pysam

    with pysam.AlignmentFile(str(path), "rb", check_sq=False) as bam:
        for read in bam.fetch(until_eof=True):
            if read.query_sequence is not None and read.query_qualities is not None:
                qual_str = "".join(chr(q + 33) for q in read.query_qualities)
                yield read.query_name or "", read.query_sequence, qual_str


def read_bam(path: Path) -> pysam.AlignmentFile:
    """Open a BAM file for reading."""
    import pysam

    return pysam.AlignmentFile(str(path), "rb")


def write_fastq(
    records: Iterator[tuple[str, str, str]] | list[tuple[str, str, str]],
    path: Path,
    *,
    compress: bool = False,
) -> int:
    """Write FASTQ records to file.

    Returns:
        Number of records written.
    """
    count = 0
    if compress or path.suffix == ".gz":
        opener = gzip.open(path, "wt")
    else:
        opener = open(path, "w")

    with opener as f:
        for read_id, seq, qual in records:
            f.write(f"@{read_id}\n{seq}\n+\n{qual}\n")
            count += 1
    return count


def write_fasta(
    records: Iterator[tuple[str, str]] | list[tuple[str, str]],
    path: Path,
    *,
    line_width: int = 80,
) -> int:
    """Write FASTA records to file.

    Returns:
        Number of records written.
    """
    count = 0
    with open(path, "w") as f:
        for name, seq in records:
            f.write(f">{name}\n")
            for i in range(0, len(seq), line_width):
                f.write(seq[i : i + line_width] + "\n")
            count += 1
    return count


def read_fasta(path: Path) -> Iterator[tuple[str, str]]:
    """Read FASTA records.

    Yields:
        Tuples of (name, sequence).
    """
    name = ""
    seq_parts: list[str] = []

    opener = gzip.open(path, "rt") if _is_gzipped(path) else open(path)
    with opener as f:
        for line in f:
            line = line.strip()
            if line.startswith(">"):
                if name:
                    yield name, "".join(seq_parts)
                name = line[1:].split()[0]
                seq_parts = []
            elif line:
                seq_parts.append(line)
        if name:
            yield name, "".join(seq_parts)


def index_bam(path: Path, *, sort: bool = True, threads: int = 4) -> Path:
    """Sort and index a BAM file if needed.

    Returns:
        Path to the sorted, indexed BAM.
    """
    from immunopore.utils.external import run_command

    sorted_path = path.with_suffix(".sorted.bam") if sort else path

    if sort:
        run_command(
            [
                "samtools",
                "sort",
                "-@",
                str(threads),
                "-o",
                str(sorted_path),
                str(path),
            ]
        )
    else:
        sorted_path = path

    # Index
    run_command(["samtools", "index", "-@", str(threads), str(sorted_path)])

    return sorted_path


def compute_n50(lengths: list[int]) -> int:
    """Compute N50 from a list of lengths."""
    if not lengths:
        return 0
    sorted_lengths = sorted(lengths, reverse=True)
    total = sum(sorted_lengths)
    running = 0
    for length in sorted_lengths:
        running += length
        if running >= total / 2:
            return length
    return sorted_lengths[-1]


def compute_n90(lengths: list[int]) -> int:
    """Compute N90 from a list of lengths."""
    if not lengths:
        return 0
    sorted_lengths = sorted(lengths, reverse=True)
    total = sum(sorted_lengths)
    running = 0
    for length in sorted_lengths:
        running += length
        if running >= total * 0.9:
            return length
    return sorted_lengths[-1]


def parse_paf(path: Path) -> pl.DataFrame:
    """Parse a minimap2 PAF file into a Polars DataFrame."""
    columns = [
        "query_name",
        "query_length",
        "query_start",
        "query_end",
        "strand",
        "target_name",
        "target_length",
        "target_start",
        "target_end",
        "residue_matches",
        "alignment_block_length",
        "mapping_quality",
    ]

    rows: list[dict[str, str | int]] = []
    with open(path) as f:
        for line in f:
            fields = line.strip().split("\t")
            if len(fields) < 12:
                continue
            row: dict[str, str | int] = {
                "query_name": fields[0],
                "query_length": int(fields[1]),
                "query_start": int(fields[2]),
                "query_end": int(fields[3]),
                "strand": fields[4],
                "target_name": fields[5],
                "target_length": int(fields[6]),
                "target_start": int(fields[7]),
                "target_end": int(fields[8]),
                "residue_matches": int(fields[9]),
                "alignment_block_length": int(fields[10]),
                "mapping_quality": int(fields[11]),
            }
            rows.append(row)

    if not rows:
        return pl.DataFrame(
            schema={
                col: pl.Utf8 if col in ("query_name", "target_name", "strand") else pl.Int64
                for col in columns
            }
        )

    return pl.DataFrame(rows)


def phred_to_error_prob(phred: int) -> float:
    """Convert Phred score to error probability."""
    return 10 ** (-phred / 10)


def mean_phred(quality_string: str) -> float:
    """Compute mean Phred quality from a quality string."""
    if not quality_string:
        return 0.0
    scores = [ord(c) - 33 for c in quality_string]
    return sum(scores) / len(scores)
