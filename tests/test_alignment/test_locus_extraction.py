"""Tests for locus extraction."""

from __future__ import annotations

from pathlib import Path

import pysam
import pytest

from immunopore.alignment.locus_extraction import extract_locus_reads
from immunopore.config import LocusConfig


def _create_synthetic_bam(bam_path: Path, chrom: str = "chr14", start: int = 105600000, n_reads: int = 10) -> Path:
    """Create a synthetic BAM with reads at known coordinates."""
    header = pysam.AlignmentHeader.from_dict({
        "HD": {"VN": "1.6", "SO": "coordinate"},
        "SQ": [{"SN": chrom, "LN": 107043718}],
    })

    with pysam.AlignmentFile(str(bam_path), "wb", header=header) as bam:
        for i in range(n_reads):
            a = pysam.AlignedSegment(header)
            a.query_name = f"read_{i:04d}"
            a.query_sequence = "ACGT" * 250
            a.flag = 0
            a.reference_id = 0
            a.reference_start = start + i * 100
            a.mapping_quality = 60
            a.cigar = [(0, 1000)]  # 1000M
            a.query_qualities = pysam.qualitystring_to_array("I" * 1000)
            bam.write(a)

    pysam.sort("-o", str(bam_path) + ".sorted", str(bam_path))
    import shutil
    shutil.move(str(bam_path) + ".sorted", str(bam_path))
    pysam.index(str(bam_path))

    return bam_path


class TestExtractLocusReads:
    def test_extract_reads_at_locus(self, tmp_path: Path) -> None:
        bam = _create_synthetic_bam(
            tmp_path / "test.bam",
            chrom="chr14",
            start=105600000,
            n_reads=10,
        )
        locus = LocusConfig(chrom="chr14", start=105586437, end=106879844)
        output_dir = tmp_path / "locus_out"

        result = extract_locus_reads(bam, "IGH", locus, output_dir, flank_size=0)

        assert result.locus == "IGH"
        assert result.reads_extracted == 10
        assert result.output_fastq is not None
        assert result.output_fastq.exists()

    def test_extract_no_reads(self, tmp_path: Path) -> None:
        bam = _create_synthetic_bam(
            tmp_path / "test.bam",
            chrom="chr14",
            start=1000,  # Far from IGH
            n_reads=5,
        )
        locus = LocusConfig(chrom="chr14", start=105586437, end=106879844)
        output_dir = tmp_path / "locus_out"

        result = extract_locus_reads(bam, "IGH", locus, output_dir, flank_size=0)

        assert result.reads_extracted == 0
