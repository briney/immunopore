"""Tests for CLI entry point."""

from __future__ import annotations

import json
from pathlib import Path
from unittest.mock import MagicMock, patch

import pytest
from click.testing import CliRunner

from immunopore.cli import main


@pytest.fixture
def runner() -> CliRunner:
    return CliRunner()


class TestMainGroup:
    def test_version(self, runner: CliRunner) -> None:
        result = runner.invoke(main, ["--version"])
        assert result.exit_code == 0
        assert "immunopore" in result.output

    def test_help(self, runner: CliRunner) -> None:
        result = runner.invoke(main, ["--help"])
        assert result.exit_code == 0
        assert "ImmunoPore" in result.output

    def test_default_threads(self, runner: CliRunner) -> None:
        result = runner.invoke(main, ["--help"])
        assert "8" in result.output  # default threads


class TestCheckToolsCommand:
    @patch("immunopore.utils.external.check_all_tools")
    @patch("immunopore.utils.external.print_tool_status")
    def test_check_tools_all_present(self, mock_print, mock_check, runner: CliRunner) -> None:  # type: ignore[no-untyped-def]
        from immunopore.utils.external import ToolStatus

        mock_check.return_value = {
            "minimap2": ToolStatus(available=True, version="2.28", meets_minimum=True),
            "samtools": ToolStatus(available=True, version="1.20", meets_minimum=True),
        }

        result = runner.invoke(main, ["check-tools"])

        assert result.exit_code == 0
        mock_check.assert_called_once()
        mock_print.assert_called_once()
        assert "All required tools" in result.output

    @patch("immunopore.utils.external.check_all_tools")
    @patch("immunopore.utils.external.print_tool_status")
    def test_check_tools_missing(self, mock_print, mock_check, runner: CliRunner) -> None:  # type: ignore[no-untyped-def]
        from immunopore.utils.external import REQUIRED_TOOLS, ToolStatus

        # Simulate missing required tool
        statuses = {}
        for tool in REQUIRED_TOOLS:
            statuses[tool.name] = ToolStatus(available=False)

        mock_check.return_value = statuses

        result = runner.invoke(main, ["check-tools"])

        assert result.exit_code == 0
        assert "Missing required tools" in result.output


class TestQCCommand:
    @patch("immunopore.qc.stats.generate_qc_plots")
    @patch("immunopore.qc.error_correction.correct_reads")
    @patch("immunopore.qc.filtering.filter_reads")
    @patch("immunopore.qc.stats.compute_read_stats")
    def test_qc_command(
        self,
        mock_stats,
        mock_filter,
        mock_correct,
        mock_plots,
        runner: CliRunner,
        tmp_path: Path,
    ) -> None:
        from immunopore.models import CorrectionStats, FilteringResult, ReadStats

        import polars as pl

        input_fq = tmp_path / "reads.fastq"
        input_fq.write_text("@r1\nACGT\n+\nIIII\n")
        output_dir = tmp_path / "output"

        mock_stats.return_value = (
            ReadStats(
                total_reads=100,
                total_bases=10000,
                n50=500,
                n90=200,
                mean_length=100.0,
                median_length=100.0,
                mean_quality=20.0,
                median_quality=20.0,
            ),
            pl.DataFrame({"length": [100], "quality": [20.0]}),
        )

        mock_filter.return_value = FilteringResult(
            reads_input=100,
            reads_passed=90,
        )

        mock_correct.return_value = CorrectionStats(
            method="skip",
            reads_input=90,
            reads_output=90,
            mean_quality_before=20.0,
            mean_quality_after=20.0,
        )

        mock_plots.return_value = ["plot1.html", "plot2.html"]

        result = runner.invoke(main, [
            "qc",
            str(input_fq),
            "-o", str(output_dir),
        ])

        assert result.exit_code == 0
        assert "QC complete" in result.output

    @patch("immunopore.qc.stats.generate_qc_plots")
    @patch("immunopore.qc.error_correction.correct_reads")
    @patch("immunopore.qc.filtering.filter_reads")
    @patch("immunopore.qc.stats.compute_read_stats")
    def test_qc_no_correction(
        self,
        mock_stats,
        mock_filter,
        mock_correct,
        mock_plots,
        runner: CliRunner,
        tmp_path: Path,
    ) -> None:
        from immunopore.models import FilteringResult, ReadStats

        import polars as pl

        input_fq = tmp_path / "reads.fastq"
        input_fq.write_text("@r1\nACGT\n+\nIIII\n")
        output_dir = tmp_path / "output"

        mock_stats.return_value = (
            ReadStats(
                total_reads=100,
                total_bases=10000,
                n50=500,
                n90=200,
                mean_length=100.0,
                median_length=100.0,
                mean_quality=20.0,
                median_quality=20.0,
            ),
            pl.DataFrame({"length": [100], "quality": [20.0]}),
        )

        mock_filter.return_value = FilteringResult(
            reads_input=100,
            reads_passed=90,
        )

        mock_plots.return_value = []

        result = runner.invoke(main, [
            "qc",
            str(input_fq),
            "-o", str(output_dir),
            "--no-correct",
        ])

        assert result.exit_code == 0
        mock_correct.assert_not_called()

    @patch("immunopore.qc.stats.generate_qc_plots")
    @patch("immunopore.qc.error_correction.correct_reads")
    @patch("immunopore.qc.filtering.filter_reads")
    @patch("immunopore.qc.stats.compute_read_stats")
    def test_qc_with_correction_stats_skip(
        self,
        mock_stats,
        mock_filter,
        mock_correct,
        mock_plots,
        runner: CliRunner,
        tmp_path: Path,
    ) -> None:
        from immunopore.models import CorrectionStats, FilteringResult, ReadStats

        import polars as pl

        input_fq = tmp_path / "reads.fastq"
        input_fq.write_text("@r1\nACGT\n+\nIIII\n")
        output_dir = tmp_path / "output"

        mock_stats.return_value = (
            ReadStats(
                total_reads=100,
                total_bases=10000,
                n50=500,
                n90=200,
                mean_length=100.0,
                median_length=100.0,
                mean_quality=20.0,
                median_quality=20.0,
            ),
            pl.DataFrame({"length": [100], "quality": [20.0]}),
        )

        mock_filter.return_value = FilteringResult(
            reads_input=100,
            reads_passed=90,
        )

        mock_correct.return_value = CorrectionStats(
            method="skip",
            reads_input=90,
            reads_output=90,
            mean_quality_before=20.0,
            mean_quality_after=20.0,
        )

        mock_plots.return_value = []

        result = runner.invoke(main, [
            "qc",
            str(input_fq),
            "-o", str(output_dir),
        ])

        assert result.exit_code == 0
        # Summary JSON should exist
        summary_path = Path(output_dir) / "qc_summary.json"
        assert summary_path.exists()

    @patch("immunopore.qc.stats.generate_qc_plots")
    @patch("immunopore.qc.error_correction.correct_reads")
    @patch("immunopore.qc.filtering.filter_reads")
    @patch("immunopore.qc.stats.compute_read_stats")
    def test_qc_with_herro_correction(
        self,
        mock_stats,
        mock_filter,
        mock_correct,
        mock_plots,
        runner: CliRunner,
        tmp_path: Path,
    ) -> None:
        from immunopore.models import CorrectionStats, FilteringResult, ReadStats

        import polars as pl

        input_fq = tmp_path / "reads.fastq"
        input_fq.write_text("@r1\nACGT\n+\nIIII\n")
        output_dir = tmp_path / "output"

        mock_stats.return_value = (
            ReadStats(
                total_reads=100,
                total_bases=10000,
                n50=500,
                n90=200,
                mean_length=100.0,
                median_length=100.0,
                mean_quality=20.0,
                median_quality=20.0,
            ),
            pl.DataFrame({"length": [100], "quality": [20.0]}),
        )

        mock_filter.return_value = FilteringResult(
            reads_input=100,
            reads_passed=90,
        )

        mock_correct.return_value = CorrectionStats(
            method="herro",
            reads_input=90,
            reads_output=88,
            mean_quality_before=20.0,
            mean_quality_after=30.0,
        )

        mock_plots.return_value = []

        result = runner.invoke(main, [
            "qc",
            str(input_fq),
            "-o", str(output_dir),
        ])

        assert result.exit_code == 0
        assert "herro" in result.output
        assert "20.0" in result.output
        assert "30.0" in result.output


class TestAnnotateCommand:
    def test_annotate_no_databases(self, runner: CliRunner, tmp_path: Path) -> None:
        asm_dir = tmp_path / "assembly"
        asm_dir.mkdir()
        output_dir = tmp_path / "output"

        result = runner.invoke(main, [
            "annotate",
            str(asm_dir),
            "-o", str(output_dir),
        ])

        assert result.exit_code == 0
        assert "Annotation complete" in result.output

    @patch("immunopore.annotation.gene_annotation.run_liftoff")
    def test_annotate_with_liftoff(self, mock_liftoff, runner: CliRunner, tmp_path: Path) -> None:  # type: ignore[no-untyped-def]
        asm_dir = tmp_path / "assembly"
        asm_dir.mkdir()
        # Create a fasta in assembly dir
        (asm_dir / "test.fasta").write_text(">ctg1\nACGT\n")

        ref = tmp_path / "ref.fasta"
        ref.write_text(">chr1\nACGT\n")
        gff = tmp_path / "ref.gff3"
        gff.write_text("")
        output_dir = tmp_path / "output"

        result = runner.invoke(main, [
            "annotate",
            str(asm_dir),
            "-o", str(output_dir),
            "--reference", str(ref),
            "--annotation-gff", str(gff),
        ])

        assert result.exit_code == 0
        mock_liftoff.assert_called_once()


class TestSetupDatabasesCommand:
    @patch("immunopore.utils.references.setup_all_databases")
    def test_setup_databases(self, mock_setup, runner: CliRunner, tmp_path: Path) -> None:  # type: ignore[no-untyped-def]
        mock_setup.return_value = {"imgt": tmp_path / "imgt"}

        result = runner.invoke(main, [
            "setup-databases",
            "-o", str(tmp_path),
        ])

        assert result.exit_code == 0
        assert "Database setup complete" in result.output
        mock_setup.assert_called_once()

    @patch("immunopore.utils.references.setup_all_databases")
    def test_setup_selective(self, mock_setup, runner: CliRunner, tmp_path: Path) -> None:  # type: ignore[no-untyped-def]
        mock_setup.return_value = {}

        result = runner.invoke(main, [
            "setup-databases",
            "-o", str(tmp_path),
            "--no-imgt",
            "--no-hla",
            "--no-kir",
        ])

        assert result.exit_code == 0
        mock_setup.assert_called_once_with(
            Path(str(tmp_path)), imgt=False, hla=False, kir=False
        )


class TestFindNovelCommand:
    @patch("immunopore.novel_alleles.detector.detect_novel_alleles")
    def test_find_novel(self, mock_detect, runner: CliRunner, tmp_path: Path) -> None:  # type: ignore[no-untyped-def]
        from immunopore.models import NovelAlleleCall, NoveltyLevel

        asm_dir = tmp_path / "assembly"
        asm_dir.mkdir()
        (asm_dir / "test.fasta").write_text(">ctg1\nACGTACGT\n")

        imgt_db = tmp_path / "imgt_db"
        imgt_db.mkdir()

        output_dir = tmp_path / "output"

        mock_detect.return_value = [
            NovelAlleleCall(
                gene="IGHV1-2",
                closest_imgt_allele="IGHV1-2*01",
                novelty_level=NoveltyLevel.NOVEL_ALLELE,
                confidence_score=0.95,
            ),
        ]

        result = runner.invoke(main, [
            "find-novel",
            str(asm_dir),
            "--imgt-db", str(imgt_db),
            "-o", str(output_dir),
        ])

        assert result.exit_code == 0
        assert "novel allele" in result.output.lower()
