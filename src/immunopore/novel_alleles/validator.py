"""Novel allele validation and confidence scoring."""

from __future__ import annotations

# Confidence score weight breakdown
CONFIDENCE_WEIGHTS = {
    "assembly_quality": 0.30,
    "read_support": 0.30,
    "haplotype_consistency": 0.20,
    "rss_integrity": 0.10,
    "coding_frame": 0.10,
}


def compute_confidence(
    *,
    assembly_quality: float = 0.0,
    read_support: float = 0.0,
    haplotype_consistency: float = 0.0,
    rss_integrity: float = 0.0,
    coding_frame: float = 0.0,
) -> float:
    """Compute composite confidence score for a novel allele call.

    Each input should be a value between 0 and 1.

    Args:
        assembly_quality: Local assembly quality score (no ambiguous bases, good coverage).
        read_support: Fraction of reads supporting the variant.
        haplotype_consistency: Whether variant is on exactly one haplotype.
        rss_integrity: RSS presence and quality score.
        coding_frame: ORF integrity score.

    Returns:
        Composite confidence score between 0 and 1.
    """
    score = (
        CONFIDENCE_WEIGHTS["assembly_quality"] * _clamp(assembly_quality)
        + CONFIDENCE_WEIGHTS["read_support"] * _clamp(read_support)
        + CONFIDENCE_WEIGHTS["haplotype_consistency"] * _clamp(haplotype_consistency)
        + CONFIDENCE_WEIGHTS["rss_integrity"] * _clamp(rss_integrity)
        + CONFIDENCE_WEIGHTS["coding_frame"] * _clamp(coding_frame)
    )
    return round(score, 4)


def _clamp(value: float, low: float = 0.0, high: float = 1.0) -> float:
    """Clamp a value to [low, high]."""
    return max(low, min(high, value))


def validate_call(
    assembly_qv: float,
    read_depth: int,
    min_depth: int = 10,
    haplotype_tag_ratio: float = 1.0,
    rss_score: float = 0.0,
    has_intact_orf: bool = True,
) -> float:
    """Validate a novel allele call and return confidence score.

    Converts raw evidence metrics into 0-1 component scores, then
    computes the weighted composite.

    Args:
        assembly_qv: Assembly QV at the variant region.
        read_depth: Number of reads spanning the variant.
        min_depth: Minimum depth for full read support score.
        haplotype_tag_ratio: Fraction of reads on the dominant haplotype.
        rss_score: RSS PWM score (0-1).
        has_intact_orf: Whether the gene segment has an intact ORF.

    Returns:
        Confidence score between 0 and 1.
    """
    # Assembly quality: QV-based
    aq = min(1.0, assembly_qv / 40.0)

    # Read support: depth-based
    rs = min(1.0, read_depth / min_depth)

    # Haplotype consistency
    hc = haplotype_tag_ratio

    # RSS integrity
    ri = rss_score

    # Coding frame
    cf = 1.0 if has_intact_orf else 0.0

    return compute_confidence(
        assembly_quality=aq,
        read_support=rs,
        haplotype_consistency=hc,
        rss_integrity=ri,
        coding_frame=cf,
    )
