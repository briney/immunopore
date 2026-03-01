"""Tests for assembly and coverage metrics."""

from __future__ import annotations

from pathlib import Path
from unittest.mock import patch

import polars as pl
import pytest

from immunopore.reporting.metrics import (
    compute_assembly_metrics,
    parse_mosdepth_output,
    run_mosdepth,
)
from immunopore.utils.io import write_fasta


class TestComputeAssemblyMetrics:
    def test_single_contig(self, tmp_path: Path) -> None:
        fa = tmp_path / "assembly.fasta"
        write_fasta([("ctg1", "ACGT" * 2500)], fa)  # 10kb

        metrics = compute_assembly_metrics(fa, "IGH", expected_length=1250000)

        assert metrics.locus == "IGH"
        assert metrics.num_contigs == 1
        assert metrics.total_length == 10000
        assert metrics.n50 == 10000
        assert metrics.largest_contig == 10000
        assert metrics.completeness == pytest.approx(10000 / 1250000)

    def test_multiple_contigs(self, tmp_path: Path) -> None:
        fa = tmp_path / "assembly.fasta"
        write_fasta([
            ("ctg1", "ACGT" * 1000),  # 4kb
            ("ctg2", "ACGT" * 2000),  # 8kb
        ], fa)

        metrics = compute_assembly_metrics(fa, "IGH", expected_length=12000)

        assert metrics.num_contigs == 2
        assert metrics.total_length == 12000
        assert metrics.largest_contig == 8000
        assert metrics.completeness == pytest.approx(1.0)

    def test_gaps_counted(self, tmp_path: Path) -> None:
        fa = tmp_path / "assembly.fasta"
        write_fasta([("scaffold", "ACGT" * 100 + "N" * 50 + "ACGT" * 100)], fa)

        metrics = compute_assembly_metrics(fa, "test", expected_length=1000)

        assert metrics.num_gaps == 1
        assert metrics.total_gap_length == 50

    def test_empty_assembly(self, tmp_path: Path) -> None:
        fa = tmp_path / "empty.fasta"
        fa.write_text("")

        metrics = compute_assembly_metrics(fa, "test", expected_length=1000)
        assert metrics.num_contigs == 0
        assert metrics.completeness == 0.0

    def test_multiple_gaps(self, tmp_path: Path) -> None:
        fa = tmp_path / "assembly.fasta"
        write_fasta([
            ("scaffold", "ACGT" * 10 + "NNN" + "ACGT" * 10 + "NNNNN" + "ACGT" * 10)
        ], fa)

        metrics = compute_assembly_metrics(fa, "test", expected_length=1000)

        assert metrics.num_gaps == 2
        assert metrics.total_gap_length == 8  # 3 + 5

    def test_gap_at_end(self, tmp_path: Path) -> None:
        fa = tmp_path / "assembly.fasta"
        write_fasta([("scaffold", "ACGT" * 10 + "NNN")], fa)

        metrics = compute_assembly_metrics(fa, "test", expected_length=1000)

        assert metrics.num_gaps == 1
        assert metrics.total_gap_length == 3

    def test_completeness_capped(self, tmp_path: Path) -> None:
        fa = tmp_path / "assembly.fasta"
        write_fasta([("ctg1", "ACGT" * 1000)], fa)  # 4kb

        metrics = compute_assembly_metrics(fa, "test", expected_length=1000)

        # Completeness should be capped at 2.0 (200%)
        assert metrics.completeness == 2.0

    def test_zero_expected_length(self, tmp_path: Path) -> None:
        fa = tmp_path / "assembly.fasta"
        write_fasta([("ctg1", "ACGT")], fa)

        metrics = compute_assembly_metrics(fa, "test", expected_length=0)
        assert metrics.completeness == 0.0

    def test_haplotype_parameter(self, tmp_path: Path) -> None:
        fa = tmp_path / "assembly.fasta"
        write_fasta([("ctg1", "ACGT")], fa)

        metrics = compute_assembly_metrics(fa, "IGH", expected_length=1000, haplotype=1)
        assert metrics.haplotype == 1

    def test_qv_estimate_parameter(self, tmp_path: Path) -> None:
        fa = tmp_path / "assembly.fasta"
        write_fasta([("ctg1", "ACGT")], fa)

        metrics = compute_assembly_metrics(
            fa, "IGH", expected_length=1000, qv_estimate=45.5
        )
        assert metrics.qv_estimate == pytest.approx(45.5)

    def test_lowercase_n_not_gap(self, tmp_path: Path) -> None:
        fa = tmp_path / "assembly.fasta"
        # lowercase n should still be counted as gap (base.upper() == "N")
        write_fasta([("scaffold", "ACGT" * 10 + "nnn" + "ACGT" * 10)], fa)

        metrics = compute_assembly_metrics(fa, "test", expected_length=1000)

        assert metrics.num_gaps == 1
        assert metrics.total_gap_length == 3


class TestRunMosdepth:
    @patch("immunopore.reporting.metrics.run_command")
    def test_basic_call(self, mock_cmd, tmp_path: Path) -> None:  # type: ignore[no-untyped-def]
        bam = tmp_path / "aligned.bam"
        bam.touch()
        prefix = tmp_path / "coverage" / "sample"

        result = run_mosdepth(bam, prefix)

        assert result == Path(f"{prefix}.mosdepth.summary.txt")
        assert prefix.parent.exists()
        mock_cmd.assert_called_once()
        cmd = mock_cmd.call_args[0][0]
        assert cmd[0] == "mosdepth"
        assert "--threads" in cmd

    @patch("immunopore.reporting.metrics.run_command")
    def test_with_bed(self, mock_cmd, tmp_path: Path) -> None:  # type: ignore[no-untyped-def]
        bam = tmp_path / "aligned.bam"
        bam.touch()
        bed = tmp_path / "targets.bed"
        bed.write_text("chr14\t100\t200\n")
        prefix = tmp_path / "sample"

        run_mosdepth(bam, prefix, bed_path=bed)

        cmd = mock_cmd.call_args[0][0]
        assert "--by" in cmd
        assert str(bed) in cmd

    @patch("immunopore.reporting.metrics.run_command")
    def test_with_thresholds(self, mock_cmd, tmp_path: Path) -> None:  # type: ignore[no-untyped-def]
        bam = tmp_path / "aligned.bam"
        bam.touch()
        prefix = tmp_path / "sample"

        run_mosdepth(bam, prefix, thresholds=[1, 5, 10, 20])

        cmd = mock_cmd.call_args[0][0]
        assert "--thresholds" in cmd
        t_idx = cmd.index("--thresholds")
        assert cmd[t_idx + 1] == "1,5,10,20"

    @patch("immunopore.reporting.metrics.run_command")
    def test_custom_threads(self, mock_cmd, tmp_path: Path) -> None:  # type: ignore[no-untyped-def]
        bam = tmp_path / "aligned.bam"
        bam.touch()
        prefix = tmp_path / "sample"

        run_mosdepth(bam, prefix, threads=16)

        cmd = mock_cmd.call_args[0][0]
        t_idx = cmd.index("--threads")
        assert cmd[t_idx + 1] == "16"


class TestParseMosdepthOutput:
    def test_basic_parsing(self, tmp_path: Path) -> None:
        summary = tmp_path / "mosdepth.summary.txt"
        summary.write_text(
            "chrom\tlength\tbases\tmean\tmin_cov\tmax_cov\n"
            "chr14\t107043718\t5000000\t46.7\t0\t200\n"
            "chr22\t50818468\t2000000\t39.3\t0\t150\n"
        )

        df = parse_mosdepth_output(summary)

        assert len(df) == 2
        assert df["chrom"][0] == "chr14"
        assert df["length"][0] == 107043718
        assert df["bases"][0] == 5000000
        assert df["mean"][0] == pytest.approx(46.7)
        assert df["min"][0] == 0
        assert df["max"][0] == 200

    def test_empty_file(self, tmp_path: Path) -> None:
        summary = tmp_path / "mosdepth.summary.txt"
        summary.write_text("chrom\tlength\tbases\tmean\n")

        df = parse_mosdepth_output(summary)

        assert df.is_empty()
        assert "chrom" in df.columns

    def test_minimal_fields(self, tmp_path: Path) -> None:
        summary = tmp_path / "mosdepth.summary.txt"
        summary.write_text(
            "chrom\tlength\tbases\tmean\n"
            "chr14\t107043718\t5000000\t46.7\n"
        )

        df = parse_mosdepth_output(summary)

        assert len(df) == 1
        assert df["chrom"][0] == "chr14"
        assert df["min"][0] == 0
        assert df["max"][0] == 0

    def test_multiple_regions(self, tmp_path: Path) -> None:
        summary = tmp_path / "mosdepth.summary.txt"
        lines = "chrom\tlength\tbases\tmean\tmin_cov\tmax_cov\n"
        for i in range(5):
            lines += f"region_{i}\t{1000 * (i + 1)}\t{500 * (i + 1)}\t{10.0 * (i + 1)}\t0\t{50 * (i + 1)}\n"
        summary.write_text(lines)

        df = parse_mosdepth_output(summary)

        assert len(df) == 5
