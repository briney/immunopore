"""Tests for haplotype phasing."""

from __future__ import annotations

from pathlib import Path
from unittest.mock import patch

import pysam

from immunopore.alignment.phasing import split_by_haplotype


def _create_haplotagged_bam(bam_path: Path) -> Path:
    """Create a BAM with HP-tagged reads."""
    header = pysam.AlignmentHeader.from_dict({
        "HD": {"VN": "1.6"},
        "SQ": [{"SN": "chr14", "LN": 107043718}],
    })

    with pysam.AlignmentFile(str(bam_path), "wb", header=header) as bam:
        for i in range(12):
            a = pysam.AlignedSegment(header)
            a.query_name = f"read_{i:04d}"
            a.query_sequence = "ACGT" * 100
            a.flag = 0
            a.reference_id = 0
            a.reference_start = i * 1000
            a.mapping_quality = 60
            a.cigar = [(0, 400)]
            a.query_qualities = pysam.qualitystring_to_array("I" * 400)

            if i < 5:
                a.set_tag("HP", 1)
            elif i < 9:
                a.set_tag("HP", 2)
            # i >= 9: no HP tag (unphased)
            bam.write(a)

    return bam_path


class TestSplitByHaplotype:
    def test_split_hp_tagged(self, tmp_path: Path) -> None:
        bam = _create_haplotagged_bam(tmp_path / "tagged.bam")
        output_dir = tmp_path / "split"

        result = split_by_haplotype(bam, output_dir)

        assert "hp1" in result
        assert "hp2" in result
        assert "unphased" in result

        # Check FASTQ files exist and have correct counts
        from immunopore.utils.io import read_fastq

        hp1_reads = list(read_fastq(result["hp1"]))
        hp2_reads = list(read_fastq(result["hp2"]))
        unphased_reads = list(read_fastq(result["unphased"]))

        assert len(hp1_reads) == 5
        assert len(hp2_reads) == 4
        assert len(unphased_reads) == 3


class TestCallVariants:
    @patch("immunopore.alignment.phasing.run_pipeline")
    @patch("immunopore.alignment.phasing.run_command")
    def test_call_variants_command(self, mock_cmd, mock_pipeline, tmp_path: Path) -> None:  # type: ignore[no-untyped-def]
        from immunopore.alignment.phasing import call_variants_pileup

        bam = tmp_path / "test.bam"
        bam.touch()
        ref = tmp_path / "ref.fasta"
        ref.touch()
        vcf = tmp_path / "variants.vcf.gz"

        call_variants_pileup(bam, ref, vcf, region="chr14:100-200")

        pipeline_args = mock_pipeline.call_args[0][0]
        assert "bcftools" in pipeline_args[0]
        assert "-r" in pipeline_args[0]


class TestPhaseVariants:
    @patch("immunopore.alignment.phasing.run_command")
    def test_phase_command(self, mock_cmd, tmp_path: Path) -> None:  # type: ignore[no-untyped-def]
        from immunopore.alignment.phasing import phase_variants

        vcf = tmp_path / "variants.vcf"
        vcf.touch()
        bam = tmp_path / "aligned.bam"
        bam.touch()
        ref = tmp_path / "ref.fasta"
        ref.touch()
        out_vcf = tmp_path / "phased.vcf"

        phase_variants(vcf, bam, ref, out_vcf)

        cmd = mock_cmd.call_args[0][0]
        assert cmd[0] == "whatshap"
        assert cmd[1] == "phase"
