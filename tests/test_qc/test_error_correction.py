"""Tests for error correction."""

from __future__ import annotations

from pathlib import Path
from unittest.mock import patch

import pytest

from immunopore.qc.error_correction import (
    correct_reads,
    run_canu_correct,
    run_herro,
    select_correction_method,
)
from immunopore.utils.io import write_fastq


class TestSelectCorrectionMethod:
    def test_skip_for_duplex(self) -> None:
        assert select_correction_method(duplex=True) == "skip"

    def test_explicit_skip(self) -> None:
        assert select_correction_method(mode="skip") == "skip"

    def test_explicit_herro(self) -> None:
        assert select_correction_method(mode="herro") == "herro"

    def test_explicit_canu(self) -> None:
        assert select_correction_method(mode="canu") == "canu"

    @patch("immunopore.qc.error_correction.shutil.which")
    def test_auto_herro_available(self, mock_which) -> None:  # type: ignore[no-untyped-def]
        mock_which.side_effect = lambda cmd: "/usr/bin/herro" if cmd == "herro" else None
        assert select_correction_method(mode="auto") == "herro"

    @patch("immunopore.qc.error_correction.shutil.which")
    def test_auto_canu_fallback(self, mock_which) -> None:  # type: ignore[no-untyped-def]
        def which_side_effect(cmd: str) -> str | None:
            if cmd == "canu":
                return "/usr/bin/canu"
            return None
        mock_which.side_effect = which_side_effect
        assert select_correction_method(mode="auto") == "canu"

    @patch("immunopore.qc.error_correction.shutil.which", return_value=None)
    def test_auto_nothing_available(self, mock_which) -> None:  # type: ignore[no-untyped-def]
        assert select_correction_method(mode="auto") == "skip"

    def test_duplex_overrides_mode(self) -> None:
        assert select_correction_method(duplex=True, mode="herro") == "skip"


class TestRunHerro:
    @patch("immunopore.qc.error_correction.run_command")
    def test_basic_herro(self, mock_cmd, tmp_path: Path) -> None:  # type: ignore[no-untyped-def]
        input_fq = tmp_path / "input.fastq"
        write_fastq([
            ("r1", "ACGTACGT", "IIIIIIII"),
            ("r2", "GGGGGGGG", "IIIIIIII"),
        ], input_fq)

        output_fq = tmp_path / "output.fastq"

        # After herro runs, write corrected output
        def side_effect(cmd, **kwargs):  # type: ignore[no-untyped-def]
            if cmd[0] == "herro":
                write_fastq([
                    ("r1", "ACGTACGT", "IIIIIIII"),
                    ("r2", "GGGGGGGG", "IIIIIIII"),
                ], output_fq)

        mock_cmd.side_effect = side_effect

        stats = run_herro(input_fq, output_fq)

        assert stats.method == "herro"
        assert stats.reads_input == 2
        assert stats.reads_output == 2
        assert stats.mean_quality_before > 0
        assert stats.mean_quality_after > 0

    @patch("immunopore.qc.error_correction.run_command")
    def test_herro_with_model(self, mock_cmd, tmp_path: Path) -> None:  # type: ignore[no-untyped-def]
        input_fq = tmp_path / "input.fastq"
        write_fastq([("r1", "ACGT", "IIII")], input_fq)

        output_fq = tmp_path / "output.fastq"

        def side_effect(cmd, **kwargs):  # type: ignore[no-untyped-def]
            if cmd[0] == "herro":
                write_fastq([("r1", "ACGT", "IIII")], output_fq)

        mock_cmd.side_effect = side_effect

        stats = run_herro(input_fq, output_fq, model="/path/to/model")

        # Check that model flag was passed
        herro_calls = [c for c in mock_cmd.call_args_list if c[0][0][0] == "herro"]
        assert len(herro_calls) == 1
        herro_cmd = herro_calls[0][0][0]
        assert "--model" in herro_cmd
        assert "/path/to/model" in herro_cmd

    @patch("immunopore.qc.error_correction.run_command")
    def test_herro_overlap_command(self, mock_cmd, tmp_path: Path) -> None:  # type: ignore[no-untyped-def]
        input_fq = tmp_path / "input.fastq"
        write_fastq([("r1", "ACGT", "IIII")], input_fq)

        output_fq = tmp_path / "output.fastq"

        def side_effect(cmd, **kwargs):  # type: ignore[no-untyped-def]
            if cmd[0] == "herro":
                write_fastq([("r1", "ACGT", "IIII")], output_fq)

        mock_cmd.side_effect = side_effect

        run_herro(input_fq, output_fq)

        # First call should be minimap2 for overlaps
        first_cmd = mock_cmd.call_args_list[0][0][0]
        assert first_cmd[0] == "minimap2"
        assert "ava-ont" in first_cmd


class TestRunCanuCorrect:
    @patch("immunopore.qc.error_correction.run_command")
    def test_basic_canu_no_output(self, mock_cmd, tmp_path: Path) -> None:  # type: ignore[no-untyped-def]
        input_fq = tmp_path / "input.fastq"
        write_fastq([("r1", "ACGT", "IIII")], input_fq)

        output_fq = tmp_path / "output.fastq"

        stats = run_canu_correct(input_fq, output_fq)

        assert stats.method == "canu"
        assert stats.reads_input == 1
        # No corrected output file -> 0 output reads
        assert stats.reads_output == 0
        assert stats.mean_quality_after == 0.0

    @patch("immunopore.qc.error_correction.run_command")
    def test_canu_with_corrected_output(self, mock_cmd, tmp_path: Path) -> None:  # type: ignore[no-untyped-def]
        input_fq = tmp_path / "input.fastq"
        write_fastq([
            ("r1", "ACGTACGT", "IIIIIIII"),
            ("r2", "GGGGGGGG", "IIIIIIII"),
        ], input_fq)

        output_fq = tmp_path / "output.fastq"

        # Simulate canu creating the corrected output
        def side_effect(cmd, **kwargs):  # type: ignore[no-untyped-def]
            if cmd[0] == "canu":
                canu_dir = output_fq.parent / "canu_correction"
                canu_dir.mkdir(parents=True, exist_ok=True)
                corrected = canu_dir / "corrected.correctedReads.fasta.gz"
                # Write a gzipped fasta
                import gzip
                with gzip.open(corrected, "wt") as f:
                    f.write(">r1\nACGTACGT\n>r2\nGGGGGGGG\n")

        mock_cmd.side_effect = side_effect

        stats = run_canu_correct(input_fq, output_fq)

        assert stats.method == "canu"
        assert stats.reads_input == 2
        assert stats.reads_output == 2
        assert stats.mean_quality_after == 40.0  # Assigned quality

    @patch("immunopore.qc.error_correction.run_command")
    def test_canu_custom_genome_size(self, mock_cmd, tmp_path: Path) -> None:  # type: ignore[no-untyped-def]
        input_fq = tmp_path / "input.fastq"
        write_fastq([("r1", "ACGT", "IIII")], input_fq)
        output_fq = tmp_path / "output.fastq"

        run_canu_correct(input_fq, output_fq, genome_size="5m")

        cmd = mock_cmd.call_args[0][0]
        assert "genomeSize=5m" in cmd


class TestCorrectReads:
    @patch("immunopore.qc.error_correction.shutil.which", return_value=None)
    def test_skip_mode(self, mock_which, tmp_path: Path) -> None:
        input_fq = tmp_path / "input.fastq"
        write_fastq([
            ("r1", "ACGTACGT", "IIIIIIII"),
        ], input_fq)
        output_fq = tmp_path / "output.fastq"

        stats = correct_reads(input_fq, output_fq, method="skip")

        assert stats.method == "skip"
        assert stats.reads_input == 1
        assert stats.reads_output == 1
        assert stats.mean_quality_before == stats.mean_quality_after
        # Output should exist (copied from input)
        assert output_fq.exists()

    @patch("immunopore.qc.error_correction.shutil.which", return_value=None)
    def test_duplex_skip(self, mock_which, tmp_path: Path) -> None:
        input_fq = tmp_path / "input.fastq"
        write_fastq([("r1", "ACGT", "IIII")], input_fq)
        output_fq = tmp_path / "output.fastq"

        stats = correct_reads(input_fq, output_fq, duplex=True)

        assert stats.method == "skip"

    @patch("immunopore.qc.error_correction.run_herro")
    @patch("immunopore.qc.error_correction.select_correction_method", return_value="herro")
    def test_dispatch_to_herro(self, mock_select, mock_herro, tmp_path: Path) -> None:  # type: ignore[no-untyped-def]
        from immunopore.models import CorrectionStats

        input_fq = tmp_path / "input.fastq"
        write_fastq([("r1", "ACGT", "IIII")], input_fq)
        output_fq = tmp_path / "output.fastq"

        mock_herro.return_value = CorrectionStats(
            method="herro",
            reads_input=1,
            reads_output=1,
            mean_quality_before=20.0,
            mean_quality_after=30.0,
        )

        stats = correct_reads(input_fq, output_fq, method="herro")

        assert stats.method == "herro"
        mock_herro.assert_called_once()

    @patch("immunopore.qc.error_correction.run_canu_correct")
    @patch("immunopore.qc.error_correction.select_correction_method", return_value="canu")
    def test_dispatch_to_canu(self, mock_select, mock_canu, tmp_path: Path) -> None:  # type: ignore[no-untyped-def]
        from immunopore.models import CorrectionStats

        input_fq = tmp_path / "input.fastq"
        write_fastq([("r1", "ACGT", "IIII")], input_fq)
        output_fq = tmp_path / "output.fastq"

        mock_canu.return_value = CorrectionStats(
            method="canu",
            reads_input=1,
            reads_output=1,
            mean_quality_before=20.0,
            mean_quality_after=40.0,
        )

        stats = correct_reads(input_fq, output_fq, method="canu")

        assert stats.method == "canu"
        mock_canu.assert_called_once()

    @patch("immunopore.qc.error_correction.shutil.which", return_value=None)
    def test_empty_fastq_skip(self, mock_which, tmp_path: Path) -> None:
        input_fq = tmp_path / "input.fastq"
        input_fq.write_text("")
        output_fq = tmp_path / "output.fastq"

        stats = correct_reads(input_fq, output_fq, method="skip")

        assert stats.reads_input == 0
        assert stats.reads_output == 0
        assert stats.mean_quality_before == 0.0
        assert stats.mean_quality_after == 0.0
