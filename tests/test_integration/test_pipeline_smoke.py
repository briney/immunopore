"""Integration smoke test for the full pipeline."""

from __future__ import annotations

from pathlib import Path

from click.testing import CliRunner

from immunopore.cli import main
from immunopore.utils.io import write_fastq


class TestCLISmoke:
    def test_help(self) -> None:
        runner = CliRunner()
        result = runner.invoke(main, ["--help"])
        assert result.exit_code == 0
        assert "ImmunoPore" in result.output

    def test_version(self) -> None:
        runner = CliRunner()
        result = runner.invoke(main, ["--version"])
        assert result.exit_code == 0
        assert "0.1.0" in result.output

    def test_qc_subcommand(self, tmp_path: Path) -> None:
        # Create synthetic FASTQ
        records = [
            (f"read_{i}", "ACGT" * 1000, "I" * 4000)
            for i in range(20)
        ]
        fq = tmp_path / "reads.fastq"
        write_fastq(records, fq)
        output_dir = tmp_path / "qc_output"

        runner = CliRunner()
        result = runner.invoke(main, [
            "qc", str(fq),
            "-o", str(output_dir),
            "--no-correct",
        ])
        assert result.exit_code == 0
        assert (output_dir / "filtered.fastq").exists()
        assert (output_dir / "qc_summary.json").exists()

    def test_check_tools_subcommand(self) -> None:
        runner = CliRunner()
        result = runner.invoke(main, ["check-tools"])
        assert result.exit_code == 0

    def test_subcommand_listing(self) -> None:
        runner = CliRunner()
        result = runner.invoke(main, ["--help"])
        assert "qc" in result.output
        assert "check-tools" in result.output
        assert "annotate" in result.output
        assert "find-novel" in result.output
        assert "run" in result.output
        assert "setup-databases" in result.output
