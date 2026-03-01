"""Tests for QC statistics."""

from __future__ import annotations

from pathlib import Path

import pytest

from immunopore.qc.stats import compute_read_stats
from immunopore.utils.io import write_fastq


def _make_synthetic_fastq(path: Path, n: int = 100) -> Path:
    """Create a synthetic FASTQ file with n reads."""
    import random

    random.seed(42)
    records: list[tuple[str, str, str]] = []
    for i in range(n):
        length = random.randint(500, 20000)
        seq = "".join(random.choices("ACGT", k=length))
        qual = "".join(chr(random.randint(33 + 5, 33 + 35)) for _ in range(length))
        records.append((f"read_{i:04d}", seq, qual))
    write_fastq(records, path)
    return path


class TestComputeReadStats:
    def test_basic_stats(self, tmp_path: Path) -> None:
        fq = _make_synthetic_fastq(tmp_path / "test.fastq", n=100)
        stats, df = compute_read_stats(fq)

        assert stats.total_reads == 100
        assert stats.total_bases > 0
        assert stats.n50 > 0
        assert stats.n90 > 0
        assert stats.mean_length > 0
        assert 5 <= stats.mean_quality <= 35
        assert len(df) == 100

    def test_empty_file(self, tmp_path: Path) -> None:
        fq = tmp_path / "empty.fastq"
        fq.write_text("")
        stats, df = compute_read_stats(fq)
        assert stats.total_reads == 0
        assert len(df) == 0

    def test_single_read(self, tmp_path: Path) -> None:
        fq = tmp_path / "single.fastq"
        write_fastq([("r1", "ACGTACGT", "IIIIIIII")], fq)
        stats, df = compute_read_stats(fq)
        assert stats.total_reads == 1
        assert stats.total_bases == 8
        assert stats.n50 == 8
