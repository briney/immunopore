"""Tests for Pydantic data models."""

from __future__ import annotations

import pytest
from pydantic import ValidationError

from immunopore.models import (
    AssemblyMetrics,
    AssemblyResult,
    CorrectionStats,
    FilteringResult,
    GeneSegmentAnnotation,
    HLATypingResult,
    KIRHaplotypeResult,
    LocusExtractionResult,
    NovelAlleleCall,
    NoveltyLevel,
    RSSAnnotation,
    ReadRecord,
    ReadStats,
    SampleReport,
    Variant,
)


class TestReadModels:
    def test_read_record(self) -> None:
        r = ReadRecord(read_id="read1", length=5000, mean_quality=15.0)
        assert r.read_id == "read1"
        assert r.barcode is None

    def test_read_record_with_barcode(self) -> None:
        r = ReadRecord(read_id="r2", length=3000, mean_quality=20.0, barcode="barcode01")
        assert r.barcode == "barcode01"

    def test_read_stats(self) -> None:
        s = ReadStats(
            total_reads=100,
            total_bases=500000,
            n50=6000,
            n90=2000,
            mean_length=5000.0,
            median_length=4800.0,
            mean_quality=18.0,
            median_quality=19.0,
        )
        assert s.total_reads == 100
        assert s.reads_by_barcode == {}


class TestQCModels:
    def test_filtering_result(self) -> None:
        f = FilteringResult(reads_input=1000, reads_passed=800, rejected_too_short=150, rejected_low_quality=50)
        assert f.reads_input - f.reads_passed == 200

    def test_correction_stats(self) -> None:
        c = CorrectionStats(
            method="herro",
            reads_input=1000,
            reads_output=995,
            mean_quality_before=15.0,
            mean_quality_after=28.0,
        )
        assert c.mean_quality_after > c.mean_quality_before


class TestAlignmentModels:
    def test_locus_extraction(self) -> None:
        r = LocusExtractionResult(locus="IGH", reads_extracted=500)
        assert r.output_bam is None


class TestAssemblyModels:
    def test_assembly_result(self) -> None:
        r = AssemblyResult(locus="IGH", num_contigs=3, n50=150000, assembler="flye")
        assert r.haplotype is None

    def test_assembly_metrics(self) -> None:
        m = AssemblyMetrics(
            locus="IGH",
            total_length=1200000,
            expected_length=1250000,
            completeness=0.96,
        )
        assert m.completeness == pytest.approx(0.96)


class TestAnnotationModels:
    def test_rss_annotation(self) -> None:
        rss = RSSAnnotation(
            heptamer="CACAGTG",
            heptamer_score=0.95,
            nonamer="ACAAAAACC",
            nonamer_score=0.90,
            spacer_length=23,
            spacer_quality=0.85,
            rss_type="23-RSS",
        )
        assert rss.rss_type == "23-RSS"

    def test_rss_invalid_type(self) -> None:
        with pytest.raises(ValidationError):
            RSSAnnotation(
                heptamer="CACAGTG",
                heptamer_score=0.95,
                nonamer="ACAAAAACC",
                nonamer_score=0.90,
                spacer_length=23,
                spacer_quality=0.85,
                rss_type="99-RSS",  # type: ignore[arg-type]
            )

    def test_gene_segment(self) -> None:
        g = GeneSegmentAnnotation(
            gene="IGHV1-69",
            allele="IGHV1-69*01",
            segment_type="V",
            functional_class="F",
            identity_to_imgt=100.0,
            start=1000,
            end=2000,
            strand="+",
        )
        assert g.segment_type == "V"


class TestNovelAlleleModels:
    def test_novelty_levels(self) -> None:
        assert NoveltyLevel.KNOWN.value == "known"
        assert NoveltyLevel.NOVEL_ALLELE.value == "novel_allele"

    def test_variant(self) -> None:
        v = Variant(position=150, ref="A", alt="G", variant_type="SNV")
        assert v.variant_type == "SNV"

    def test_novel_allele_call(self) -> None:
        call = NovelAlleleCall(
            gene="IGHV1-69",
            closest_imgt_allele="IGHV1-69*01",
            novelty_level=NoveltyLevel.NOVEL_ALLELE,
            variants=[Variant(position=150, ref="A", alt="G", variant_type="SNV")],
            confidence_score=0.85,
            supporting_reads=25,
            provisional_name="IGHV1-69*novel_01",
        )
        assert len(call.variants) == 1
        assert call.confidence_score == pytest.approx(0.85)


class TestHLAKIRModels:
    def test_hla_typing(self) -> None:
        h = HLATypingResult(gene="HLA-A", allele1="A*02:01:01:01", allele2="A*03:01:01:01", resolution_fields=4, confidence=0.99)
        assert h.gene == "HLA-A"

    def test_kir_haplotype(self) -> None:
        k = KIRHaplotypeResult(
            present_genes=["KIR2DL1", "KIR2DL3", "KIR3DL1"],
            framework="A",
        )
        assert k.framework == "A"


class TestSampleReport:
    def test_sample_report_minimal(self) -> None:
        r = SampleReport(sample_id="donor_001", total_reads=10000, reads_passing_qc=9500)
        assert r.novel_alleles == []
        assert r.gene_segments == []

    def test_sample_report_serialization(self) -> None:
        r = SampleReport(sample_id="donor_001")
        data = r.model_dump()
        assert data["sample_id"] == "donor_001"
        restored = SampleReport.model_validate(data)
        assert restored.sample_id == "donor_001"
