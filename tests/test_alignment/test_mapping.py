"""Tests for alignment mapping."""

from __future__ import annotations

from unittest.mock import call, patch

from pathlib import Path

from immunopore.alignment.mapping import align_contigs_to_reference, align_reads


class TestAlignReads:
    @patch("immunopore.alignment.mapping.run_command")
    @patch("immunopore.alignment.mapping.run_pipeline")
    def test_align_reads_command(self, mock_pipeline, mock_cmd, tmp_path: Path) -> None:  # type: ignore[no-untyped-def]
        reads = tmp_path / "reads.fastq"
        reads.touch()
        ref = tmp_path / "ref.fasta"
        ref.touch()
        out_bam = tmp_path / "aligned.bam"

        align_reads(reads, ref, out_bam, threads=4)

        mock_pipeline.assert_called_once()
        pipeline_args = mock_pipeline.call_args[0][0]
        assert pipeline_args[0][0] == "minimap2"
        assert "--eqx" in pipeline_args[0]
        assert "--secondary=no" in pipeline_args[0]
        assert pipeline_args[1][0] == "samtools"

        mock_cmd.assert_called_once()
        assert mock_cmd.call_args[0][0][0] == "samtools"
        assert mock_cmd.call_args[0][0][1] == "index"


class TestAlignContigsToReference:
    @patch("immunopore.alignment.mapping.run_command")
    def test_command_construction(self, mock_cmd, tmp_path: Path) -> None:  # type: ignore[no-untyped-def]
        contigs = tmp_path / "contigs.fasta"
        contigs.touch()
        ref = tmp_path / "ref.fasta"
        ref.touch()
        out_paf = tmp_path / "out.paf"

        align_contigs_to_reference(contigs, ref, out_paf, threads=2)

        cmd = mock_cmd.call_args[0][0]
        assert cmd[0] == "minimap2"
        assert "-x" in cmd
        assert "asm20" in cmd
