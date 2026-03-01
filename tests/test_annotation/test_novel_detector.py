"""Tests for novel allele detection."""

from __future__ import annotations

from pathlib import Path

import pytest

from immunopore.models import NovelAlleleCall, NoveltyLevel
from immunopore.novel_alleles.detector import (
    _compute_identity,
    _find_variants,
    consolidate_across_samples,
    detect_novel_alleles,
)
from immunopore.utils.io import write_fasta


class TestComputeIdentity:
    def test_identical(self) -> None:
        assert _compute_identity("ACGT", "ACGT") == pytest.approx(1.0)

    def test_completely_different(self) -> None:
        assert _compute_identity("AAAA", "TTTT") == pytest.approx(0.0)

    def test_partial_match(self) -> None:
        identity = _compute_identity("ACGT", "ACTT")
        assert 0.5 < identity < 1.0

    def test_empty(self) -> None:
        assert _compute_identity("", "ACGT") == 0.0

    def test_different_lengths(self) -> None:
        identity = _compute_identity("ACGT", "ACGTACGT")
        assert identity == pytest.approx(0.5)  # 4/8


class TestFindVariants:
    def test_no_variants(self) -> None:
        variants = _find_variants("ACGT", "ACGT")
        assert variants == []

    def test_snvs(self) -> None:
        variants = _find_variants("ACTT", "ACGT")
        assert len(variants) == 1
        assert variants[0].position == 2
        assert variants[0].ref == "G"
        assert variants[0].alt == "T"


class TestDetectNovelAlleles:
    def test_known_allele(self, tmp_path: Path) -> None:
        db_path = tmp_path / "imgt.fasta"
        write_fasta([("IGHV1-69*01", "ACGTACGTACGTACGT")], db_path)

        calls = detect_novel_alleles(
            {"seg1": "ACGTACGTACGTACGT"},
            db_path,
            tmp_path / "out",
        )
        assert len(calls) == 1
        assert calls[0].novelty_level == NoveltyLevel.KNOWN

    def test_novel_allele(self, tmp_path: Path) -> None:
        db_path = tmp_path / "imgt.fasta"
        write_fasta([("IGHV1-69*01", "ACGTACGTACGTACGT" * 10)], db_path)

        # 97% identity => NOVEL_ALLELE
        query = "ACGTACGTACGTACGT" * 10
        query = query[:5] + "T" + query[6:]  # One SNV in 160 bp ~ 99.4%

        calls = detect_novel_alleles(
            {"seg1": query},
            db_path,
            tmp_path / "out",
            min_identity_known=1.0,
            min_identity_novel_allele=0.95,
        )
        assert len(calls) == 1
        assert calls[0].novelty_level == NoveltyLevel.NOVEL_ALLELE
        assert calls[0].provisional_name.startswith("IGHV1-69*novel_")


class TestConsolidation:
    def test_merge_across_samples(self) -> None:
        call1 = NovelAlleleCall(
            gene="IGHV1-69",
            closest_imgt_allele="IGHV1-69*01",
            novelty_level=NoveltyLevel.NOVEL_ALLELE,
            variants=[{"position": 150, "ref": "A", "alt": "G", "variant_type": "SNV"}],
            confidence_score=0.7,
            supporting_reads=15,
            provisional_name="IGHV1-69*novel_01",
        )
        call2 = NovelAlleleCall(
            gene="IGHV1-69",
            closest_imgt_allele="IGHV1-69*01",
            novelty_level=NoveltyLevel.NOVEL_ALLELE,
            variants=[{"position": 150, "ref": "A", "alt": "G", "variant_type": "SNV"}],
            confidence_score=0.75,
            supporting_reads=20,
            provisional_name="IGHV1-69*novel_01",
        )

        result = consolidate_across_samples({
            "sample1": [call1],
            "sample2": [call2],
        })
        assert len(result) == 1
        assert result[0].confidence_score > 0.75  # Boosted
        assert result[0].supporting_reads == 35  # Summed
