"""Tests for confidence scoring and validation."""

from __future__ import annotations

import pytest

from immunopore.novel_alleles.validator import compute_confidence, validate_call


class TestComputeConfidence:
    def test_all_perfect(self) -> None:
        score = compute_confidence(
            assembly_quality=1.0,
            read_support=1.0,
            haplotype_consistency=1.0,
            rss_integrity=1.0,
            coding_frame=1.0,
        )
        assert score == pytest.approx(1.0)

    def test_all_zero(self) -> None:
        score = compute_confidence()
        assert score == pytest.approx(0.0)

    def test_partial(self) -> None:
        score = compute_confidence(
            assembly_quality=0.8,
            read_support=0.5,
            haplotype_consistency=0.7,
            rss_integrity=0.6,
            coding_frame=1.0,
        )
        assert 0.5 < score < 0.8

    def test_clamping(self) -> None:
        score = compute_confidence(
            assembly_quality=2.0,  # Over 1.0
            read_support=-0.5,  # Under 0.0
        )
        assert 0.0 <= score <= 1.0


class TestValidateCall:
    def test_high_quality_call(self) -> None:
        score = validate_call(
            assembly_qv=40.0,
            read_depth=50,
            haplotype_tag_ratio=0.95,
            rss_score=0.9,
            has_intact_orf=True,
        )
        assert score > 0.8

    def test_low_quality_call(self) -> None:
        score = validate_call(
            assembly_qv=10.0,
            read_depth=3,
            haplotype_tag_ratio=0.5,
            rss_score=0.2,
            has_intact_orf=False,
        )
        assert score < 0.5
