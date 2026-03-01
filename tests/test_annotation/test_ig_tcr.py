"""Tests for Ig/TCR annotation."""

from __future__ import annotations

import pytest

from immunopore.annotation.ig_tcr import (
    _score_pwm,
    classify_segment,
    score_rss,
    HEPTAMER_PWM,
    NONAMER_PWM,
)
from immunopore.models import RSSAnnotation


class TestRSSScoring:
    def test_canonical_heptamer_scores_high(self) -> None:
        score = _score_pwm("CACAGTG", HEPTAMER_PWM)
        assert score > 0.9

    def test_scrambled_heptamer_scores_low(self) -> None:
        score = _score_pwm("TTTTTTT", HEPTAMER_PWM)
        assert score < 0.3

    def test_canonical_nonamer_scores_high(self) -> None:
        score = _score_pwm("ACAAAAACC", NONAMER_PWM)
        assert score > 0.9

    def test_wrong_length_scores_zero(self) -> None:
        assert _score_pwm("ACG", HEPTAMER_PWM) == 0.0

    def test_score_rss_23(self) -> None:
        # Construct a synthetic 23-RSS: heptamer + 23bp spacer + nonamer
        seq = "CACAGTG" + "A" * 23 + "ACAAAAACC" + "N" * 20
        result = score_rss(seq, "23-RSS")
        assert result is not None
        assert result.rss_type == "23-RSS"
        assert result.heptamer_score > 0.8
        assert result.nonamer_score > 0.8

    def test_score_rss_12(self) -> None:
        seq = "CACAGTG" + "A" * 12 + "ACAAAAACC" + "N" * 20
        result = score_rss(seq, "12-RSS")
        assert result is not None
        assert result.spacer_length == 12

    def test_score_rss_too_short(self) -> None:
        result = score_rss("ACGT", "23-RSS")
        assert result is None


class TestClassifySegment:
    def test_functional_v_segment(self) -> None:
        # Sequence with TGT (Cys), no stops, good RSS
        seq = "ATGTGTCGACCCGGG"  # Contains TGT, no premature stops
        rss = RSSAnnotation(
            heptamer="CACAGTG", heptamer_score=0.95,
            nonamer="ACAAAAACC", nonamer_score=0.90,
            spacer_length=23, spacer_quality=0.8,
            rss_type="23-RSS",
        )
        assert classify_segment(seq, rss, "V") == "F"

    def test_pseudogene_with_stop(self) -> None:
        # Sequence with premature stop
        seq = "ATGTAAACGTGTCCC"  # TAA at position 3
        rss = RSSAnnotation(
            heptamer="CACAGTG", heptamer_score=0.95,
            nonamer="ACAAAAACC", nonamer_score=0.90,
            spacer_length=23, spacer_quality=0.8,
            rss_type="23-RSS",
        )
        assert classify_segment(seq, rss, "V") == "P"

    def test_orf_no_rss(self) -> None:
        seq = "ATGTGTCGACCCGGG"
        assert classify_segment(seq, None, "V") == "ORF"
