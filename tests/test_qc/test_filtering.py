"""Tests for read filtering."""

from __future__ import annotations

from pathlib import Path

from immunopore.qc.filtering import filter_reads
from immunopore.utils.io import write_fastq


class TestFilterReads:
    def test_length_filtering(self, tmp_path: Path) -> None:
        records = [
            ("short", "ACGT", "IIII"),  # 4 bp - too short
            ("good", "A" * 5000, "I" * 5000),  # 5000 bp - passes
            ("long", "A" * 300000, "I" * 300000),  # 300k bp - too long
        ]
        fq = tmp_path / "input.fastq"
        write_fastq(records, fq)

        result = filter_reads(
            fq, tmp_path / "filtered.fastq",
            min_length=1000, max_length=200000, min_quality=0.0,
        )
        assert result.reads_input == 3
        assert result.reads_passed == 1
        assert result.rejected_too_short == 1
        assert result.rejected_too_long == 1

    def test_quality_filtering(self, tmp_path: Path) -> None:
        records = [
            ("low_q", "ACGTACGT", "!!!!!!!!" ),  # Q0
            ("high_q", "ACGTACGT", "IIIIIIII"),  # Q40
        ]
        fq = tmp_path / "input.fastq"
        write_fastq(records, fq)

        result = filter_reads(
            fq, tmp_path / "filtered.fastq",
            min_length=1, max_length=100, min_quality=10.0,
        )
        assert result.reads_passed == 1
        assert result.rejected_low_quality == 1

    def test_all_pass(self, tmp_path: Path) -> None:
        records = [
            ("r1", "A" * 5000, "I" * 5000),
            ("r2", "A" * 10000, "I" * 10000),
        ]
        fq = tmp_path / "input.fastq"
        write_fastq(records, fq)

        result = filter_reads(
            fq, tmp_path / "filtered.fastq",
            min_length=1000, max_length=200000, min_quality=10.0,
        )
        assert result.reads_passed == 2
        assert result.rejected_too_short == 0

    def test_empty_input(self, tmp_path: Path) -> None:
        fq = tmp_path / "empty.fastq"
        fq.write_text("")

        result = filter_reads(fq, tmp_path / "filtered.fastq")
        assert result.reads_input == 0
        assert result.reads_passed == 0
