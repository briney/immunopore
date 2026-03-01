"""Tests for summary report generation."""

from __future__ import annotations

from pathlib import Path

from immunopore.models import AssemblyMetrics, SampleReport
from immunopore.reporting.summary import (
    build_sample_report,
    generate_cross_sample_summary,
    generate_html_report,
)


class TestBuildSampleReport:
    def test_basic_report(self) -> None:
        report = build_sample_report(
            "donor_001",
            barcode="barcode01",
            total_reads=10000,
            reads_passing_qc=9500,
        )
        assert report.sample_id == "donor_001"
        assert report.total_reads == 10000


class TestGenerateHTMLReport:
    def test_generates_html(self, tmp_path: Path) -> None:
        report = SampleReport(
            sample_id="donor_001",
            barcode="barcode01",
            total_reads=10000,
            reads_passing_qc=9500,
            reads_per_locus={"IGH": 500, "IGK": 300},
            assembly_metrics={"IGH": AssemblyMetrics(locus="IGH", num_contigs=2, total_length=1000000, n50=600000, expected_length=1250000, completeness=0.8)},
        )

        html_path = tmp_path / "report.html"
        result = generate_html_report(report, html_path)

        assert result.exists()
        content = result.read_text()
        assert "donor_001" in content
        assert "10,000" in content
        assert "IGH" in content
        assert "<html>" in content


class TestCrossSampleSummary:
    def test_generates_tsv(self, tmp_path: Path) -> None:
        reports = [
            SampleReport(sample_id="s1", total_reads=1000, reads_passing_qc=900),
            SampleReport(sample_id="s2", total_reads=2000, reads_passing_qc=1800),
        ]
        tsv_path = tmp_path / "summary.tsv"
        result = generate_cross_sample_summary(reports, tsv_path)

        assert result.exists()
        lines = result.read_text().strip().split("\n")
        assert len(lines) == 3  # header + 2 rows
        assert "s1" in lines[1]
        assert "s2" in lines[2]
