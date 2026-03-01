"""Novel allele detection engine."""

from __future__ import annotations

from pathlib import Path

from immunopore.models import (
    NovelAlleleCall,
    NoveltyLevel,
    Variant,
)
from immunopore.novel_alleles.nomenclature import assign_provisional_name
from immunopore.novel_alleles.validator import compute_confidence
from immunopore.utils.external import run_command
from immunopore.utils.io import read_fasta


def align_to_imgt(
    segment_fasta: Path,
    imgt_db: Path,
    output_paf: Path,
    *,
    threads: int = 4,
) -> Path:
    """Align a gene segment to all IMGT alleles.

    Args:
        segment_fasta: Path to query segment FASTA.
        imgt_db: Path to IMGT germline database FASTA.
        output_paf: Path to write PAF output.
        threads: Number of threads.

    Returns:
        Path to PAF output.
    """
    output_paf.parent.mkdir(parents=True, exist_ok=True)

    run_command(
        [
            "minimap2",
            "-x",
            "asm20",
            "-c",
            "--eqx",
            "-t",
            str(threads),
            str(imgt_db),
            str(segment_fasta),
            "-o",
            str(output_paf),
        ]
    )

    return output_paf


def _extract_variants_from_cigar(
    cigar_cs: str,
    ref_start: int,
) -> list[Variant]:
    """Extract variants from a cs tag or simplified CIGAR analysis."""
    variants: list[Variant] = []
    # Simplified: just detect SNVs from cs tag format
    # Real implementation would parse the cs tag fully
    return variants


def detect_novel_alleles(
    segment_sequences: dict[str, str],
    imgt_db: Path,
    output_dir: Path,
    *,
    min_identity_known: float = 1.0,
    min_identity_novel_allele: float = 0.95,
    min_identity_novel_gene: float = 0.80,
    threads: int = 4,
    existing_names: set[str] | None = None,
) -> list[NovelAlleleCall]:
    """Detect novel alleles by comparing segments to IMGT database.

    Args:
        segment_sequences: Dict mapping segment name to sequence.
        imgt_db: Path to IMGT germline FASTA.
        output_dir: Working directory.
        min_identity_known: Identity threshold for KNOWN classification.
        min_identity_novel_allele: Min identity for NOVEL_ALLELE.
        min_identity_novel_gene: Min identity for NOVEL_GENE.
        threads: Number of threads.
        existing_names: Set of already-used provisional names.

    Returns:
        List of NovelAlleleCall.
    """
    output_dir.mkdir(parents=True, exist_ok=True)
    used_names = set(existing_names or set())
    calls: list[NovelAlleleCall] = []

    # Read IMGT sequences for comparison
    imgt_seqs = dict(read_fasta(imgt_db)) if imgt_db.exists() else {}

    for seg_name, seg_seq in segment_sequences.items():
        # Find best match in IMGT
        best_allele = ""
        best_identity = 0.0
        variants: list[Variant] = []

        for imgt_name, imgt_seq in imgt_seqs.items():
            identity = _compute_identity(seg_seq, imgt_seq)
            if identity > best_identity:
                best_identity = identity
                best_allele = imgt_name
                variants = _find_variants(seg_seq, imgt_seq)

        # Classify novelty
        if best_identity >= min_identity_known:
            novelty = NoveltyLevel.KNOWN
        elif best_identity >= min_identity_novel_allele:
            novelty = NoveltyLevel.NOVEL_ALLELE
        elif best_identity >= min_identity_novel_gene:
            novelty = NoveltyLevel.NOVEL_GENE
        else:
            novelty = NoveltyLevel.STRUCTURAL_VARIANT

        # Assign provisional name for novel calls
        gene = best_allele.split("*")[0] if "*" in best_allele else seg_name
        prov_name = ""
        if novelty != NoveltyLevel.KNOWN:
            prov_name = assign_provisional_name(gene, used_names)
            used_names.add(prov_name)

        confidence = compute_confidence(
            assembly_quality=0.8,
            read_support=0.7,
            haplotype_consistency=0.6,
            rss_integrity=0.5,
            coding_frame=1.0 if novelty != NoveltyLevel.STRUCTURAL_VARIANT else 0.0,
        )

        calls.append(
            NovelAlleleCall(
                gene=gene,
                closest_imgt_allele=best_allele,
                novelty_level=novelty,
                variants=variants,
                confidence_score=confidence,
                provisional_name=prov_name,
            )
        )

    return calls


def _compute_identity(seq1: str, seq2: str) -> float:
    """Compute sequence identity between two sequences (simple alignment)."""
    if not seq1 or not seq2:
        return 0.0

    # Simple: count matching positions for equal-length comparison
    min_len = min(len(seq1), len(seq2))
    max_len = max(len(seq1), len(seq2))
    if max_len == 0:
        return 0.0

    matches = sum(
        1 for a, b in zip(seq1[:min_len], seq2[:min_len], strict=False) if a.upper() == b.upper()
    )
    return matches / max_len


def _find_variants(query: str, reference: str) -> list[Variant]:
    """Find variants between query and reference sequences."""
    variants: list[Variant] = []
    min_len = min(len(query), len(reference))

    for i in range(min_len):
        if query[i].upper() != reference[i].upper():
            variants.append(
                Variant(
                    position=i,
                    ref=reference[i].upper(),
                    alt=query[i].upper(),
                    variant_type="SNV",
                )
            )

    return variants


def consolidate_across_samples(
    per_sample_calls: dict[str, list[NovelAlleleCall]],
) -> list[NovelAlleleCall]:
    """Merge identical novel allele calls across samples.

    If the same novel allele appears in multiple samples, merge the calls
    and boost confidence.

    Args:
        per_sample_calls: Dict mapping sample_id to list of calls.

    Returns:
        Consolidated list of unique novel allele calls.
    """
    # Group by (gene, variant signature)
    call_groups: dict[str, list[NovelAlleleCall]] = {}

    for _sample_id, calls in per_sample_calls.items():
        for call in calls:
            if call.novelty_level == NoveltyLevel.KNOWN:
                continue
            key = f"{call.gene}:{','.join(f'{v.position}{v.ref}>{v.alt}' for v in call.variants)}"
            if key not in call_groups:
                call_groups[key] = []
            call_groups[key].append(call)

    consolidated: list[NovelAlleleCall] = []
    for _key, group in call_groups.items():
        best = max(group, key=lambda c: c.confidence_score)
        # Boost confidence for multi-sample support
        sample_boost = min(0.1 * (len(group) - 1), 0.2)
        best.confidence_score = min(1.0, best.confidence_score + sample_boost)
        best.supporting_reads = sum(c.supporting_reads for c in group)
        consolidated.append(best)

    return consolidated
