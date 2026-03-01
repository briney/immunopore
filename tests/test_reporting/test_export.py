"""Tests for export formatters."""

from __future__ import annotations

import json
from pathlib import Path

from immunopore.models import (
    GeneSegmentAnnotation,
    NovelAlleleCall,
    NoveltyLevel,
    SampleReport,
    Variant,
)
from immunopore.reporting.export import (
    export_airr_tsv,
    export_full_json,
    export_novel_alleles_tsv,
    write_output_directory,
)


class TestExportAIRRTsv:
    def test_airr_columns(self, tmp_path: Path) -> None:
        segments = [
            GeneSegmentAnnotation(
                gene="IGHV1-69", allele="IGHV1-69*01",
                segment_type="V", functional_class="F",
                identity_to_imgt=99.5, start=1000, end=2000, strand="+",
            ),
            GeneSegmentAnnotation(
                gene="IGHJ6", allele="IGHJ6*01",
                segment_type="J", functional_class="F",
                identity_to_imgt=100.0, start=5000, end=5100, strand="+",
            ),
        ]
        tsv_path = tmp_path / "alleles.tsv"
        export_airr_tsv(segments, tsv_path)

        content = tsv_path.read_text()
        lines = content.strip().split("\n")
        assert len(lines) == 3  # header + 2 rows

        header = lines[0].split("\t")
        assert "gene_label" in header
        assert "allele_label" in header
        assert "segment_type" in header
        assert "functional_class" in header


class TestExportNovelAllelesTsv:
    def test_novel_alleles_export(self, tmp_path: Path) -> None:
        calls = [
            NovelAlleleCall(
                gene="IGHV1-69",
                closest_imgt_allele="IGHV1-69*01",
                novelty_level=NoveltyLevel.NOVEL_ALLELE,
                variants=[Variant(position=150, ref="A", alt="G", variant_type="SNV")],
                confidence_score=0.85,
                supporting_reads=25,
                provisional_name="IGHV1-69*novel_01",
            ),
        ]
        tsv_path = tmp_path / "novel_alleles.tsv"
        export_novel_alleles_tsv(calls, tsv_path)

        content = tsv_path.read_text()
        lines = content.strip().split("\n")
        assert len(lines) == 2  # header + 1 row
        assert "IGHV1-69*novel_01" in lines[1]


class TestExportFullJson:
    def test_json_roundtrip(self, tmp_path: Path) -> None:
        report = SampleReport(
            sample_id="donor_001",
            total_reads=10000,
            reads_passing_qc=9500,
        )
        json_path = tmp_path / "report.json"
        export_full_json(report, json_path)

        data = json.loads(json_path.read_text())
        assert data["sample_id"] == "donor_001"

        restored = SampleReport.model_validate(data)
        assert restored.sample_id == "donor_001"
        assert restored.total_reads == 10000


class TestWriteOutputDirectory:
    def test_output_structure(self, tmp_path: Path) -> None:
        report = SampleReport(
            sample_id="donor_001",
            total_reads=5000,
            gene_segments=[
                GeneSegmentAnnotation(
                    gene="IGHV1-69", allele="IGHV1-69*01",
                    segment_type="V", functional_class="F",
                    identity_to_imgt=100.0, start=0, end=100, strand="+",
                ),
            ],
        )

        sample_dir = write_output_directory(report, tmp_path / "output")

        assert sample_dir.exists()
        assert (sample_dir / "report.html").exists()
        assert (sample_dir / "report.json").exists()
        assert (sample_dir / "alleles.tsv").exists()
        assert (sample_dir / "novel_alleles.tsv").exists()
        assert (sample_dir / "assembly").is_dir()
