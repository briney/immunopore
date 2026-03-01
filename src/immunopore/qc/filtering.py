"""Read filtering by length, quality, and chimera detection."""

from __future__ import annotations

from pathlib import Path

from immunopore.models import FilteringResult
from immunopore.utils.external import run_command
from immunopore.utils.io import mean_phred, read_fastq, write_fastq


def filter_reads(
    input_path: Path,
    output_path: Path,
    *,
    min_length: int = 1000,
    max_length: int = 200000,
    min_quality: float = 10.0,
) -> FilteringResult:
    """Filter reads by length and quality.

    Args:
        input_path: Path to input FASTQ/BAM.
        output_path: Path to write filtered FASTQ.
        min_length: Minimum read length.
        max_length: Maximum read length.
        min_quality: Minimum mean Phred quality.

    Returns:
        FilteringResult with per-category rejection counts.
    """
    reads_input = 0
    reads_passed = 0
    rejected_too_short = 0
    rejected_too_long = 0
    rejected_low_quality = 0

    passed_records: list[tuple[str, str, str]] = []

    for read_id, seq, qual in read_fastq(input_path):
        reads_input += 1
        length = len(seq)
        quality = mean_phred(qual)

        if length < min_length:
            rejected_too_short += 1
        elif length > max_length:
            rejected_too_long += 1
        elif quality < min_quality:
            rejected_low_quality += 1
        else:
            reads_passed += 1
            passed_records.append((read_id, seq, qual))

    write_fastq(passed_records, output_path)

    return FilteringResult(
        reads_input=reads_input,
        reads_passed=reads_passed,
        rejected_too_short=rejected_too_short,
        rejected_too_long=rejected_too_long,
        rejected_low_quality=rejected_low_quality,
    )


def detect_chimeras(
    input_fastq: Path,
    output_paf: Path,
    *,
    threads: int = 4,
) -> Path:
    """Detect chimeric reads via minimap2 self-alignment.

    Args:
        input_fastq: Path to input FASTQ.
        output_paf: Path to write self-alignment PAF.
        threads: Number of threads for minimap2.

    Returns:
        Path to the PAF output file.
    """
    run_command(
        [
            "minimap2",
            "-x",
            "ava-ont",
            "-t",
            str(threads),
            str(input_fastq),
            str(input_fastq),
            "-o",
            str(output_paf),
        ]
    )
    return output_paf
