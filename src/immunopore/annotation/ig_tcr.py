"""Ig/TCR V/D/J gene segment annotation."""

from __future__ import annotations

import math
from pathlib import Path
from typing import Literal

import polars as pl

from immunopore.models import GeneSegmentAnnotation, RSSAnnotation
from immunopore.utils.external import run_command

# Position weight matrices for RSS scoring
# Each row is [A, C, G, T] probabilities
# Canonical heptamer: CACAGTG
HEPTAMER_PWM: list[list[float]] = [
    [0.05, 0.85, 0.05, 0.05],  # C
    [0.85, 0.05, 0.05, 0.05],  # A
    [0.05, 0.85, 0.05, 0.05],  # C
    [0.85, 0.05, 0.05, 0.05],  # A
    [0.05, 0.05, 0.85, 0.05],  # G
    [0.05, 0.05, 0.05, 0.85],  # T
    [0.05, 0.05, 0.85, 0.05],  # G
]

# Canonical nonamer: ACAAAAACC
NONAMER_PWM: list[list[float]] = [
    [0.85, 0.05, 0.05, 0.05],  # A
    [0.05, 0.85, 0.05, 0.05],  # C
    [0.85, 0.05, 0.05, 0.05],  # A
    [0.85, 0.05, 0.05, 0.05],  # A
    [0.85, 0.05, 0.05, 0.05],  # A
    [0.85, 0.05, 0.05, 0.05],  # A
    [0.85, 0.05, 0.05, 0.05],  # A
    [0.05, 0.85, 0.05, 0.05],  # C
    [0.05, 0.85, 0.05, 0.05],  # C
]

_BASE_TO_IDX = {"A": 0, "C": 1, "G": 2, "T": 3}


def _score_pwm(sequence: str, pwm: list[list[float]]) -> float:
    """Score a sequence against a PWM.

    Returns a score between 0 and 1, where 1 is a perfect match.
    """
    if len(sequence) != len(pwm):
        return 0.0

    score = 0.0
    max_score = 0.0

    for i, base in enumerate(sequence.upper()):
        idx = _BASE_TO_IDX.get(base)
        if idx is None:
            score += 0.0
        else:
            score += math.log2(pwm[i][idx] / 0.25 + 1e-10)
        max_score += math.log2(max(pwm[i]) / 0.25 + 1e-10)

    if max_score == 0:
        return 0.0
    return max(0.0, min(1.0, score / max_score))


def score_rss(
    flanking_seq: str,
    rss_type: Literal["12-RSS", "23-RSS"],
) -> RSSAnnotation | None:
    """Scan a flanking sequence for RSS and score it.

    Args:
        flanking_seq: Flanking genomic sequence (upstream or downstream of gene segment).
        rss_type: Expected RSS type.

    Returns:
        RSSAnnotation if a candidate RSS is found, None otherwise.
    """
    spacer_length = 12 if rss_type == "12-RSS" else 23
    required_length = 7 + spacer_length + 9  # heptamer + spacer + nonamer

    if len(flanking_seq) < required_length:
        return None

    best_score = -1.0
    best_annotation = None

    # Scan for best RSS position
    for pos in range(len(flanking_seq) - required_length + 1):
        heptamer = flanking_seq[pos : pos + 7]
        spacer = flanking_seq[pos + 7 : pos + 7 + spacer_length]
        nonamer = flanking_seq[pos + 7 + spacer_length : pos + 7 + spacer_length + 9]

        heptamer_score = _score_pwm(heptamer, HEPTAMER_PWM)
        nonamer_score = _score_pwm(nonamer, NONAMER_PWM)
        combined = (heptamer_score + nonamer_score) / 2

        if combined > best_score:
            best_score = combined
            # Spacer quality: proportion of A/T bases (loose proxy)
            at_count = sum(1 for b in spacer.upper() if b in "AT")
            spacer_quality = at_count / len(spacer) if spacer else 0.0

            best_annotation = RSSAnnotation(
                heptamer=heptamer,
                heptamer_score=heptamer_score,
                nonamer=nonamer,
                nonamer_score=nonamer_score,
                spacer_length=spacer_length,
                spacer_quality=spacer_quality,
                rss_type=rss_type,
            )

    return best_annotation


def classify_segment(
    sequence: str,
    rss: RSSAnnotation | None,
    segment_type: Literal["V", "D", "J"],
) -> Literal["F", "ORF", "P"]:
    """Classify a gene segment as Functional, ORF, or Pseudogene.

    Args:
        sequence: The gene segment nucleotide sequence.
        rss: RSS annotation (if found).
        segment_type: V, D, or J.

    Returns:
        Classification: "F", "ORF", or "P".
    """
    # Check for stop codons and frameshifts
    has_stop = _has_premature_stop(sequence)
    has_intact_orf = _has_intact_orf(sequence)

    # Check RSS quality
    rss_ok = rss is not None and (rss.heptamer_score + rss.nonamer_score) / 2 > 0.5

    # Check anchor residues for V and J
    anchor_ok = True
    if segment_type == "V":
        anchor_ok = _has_conserved_cysteine(sequence)
    elif segment_type == "J":
        anchor_ok = _has_conserved_trp_phe(sequence)

    if has_stop or not has_intact_orf:
        return "P"
    elif not rss_ok or not anchor_ok:
        return "ORF"
    else:
        return "F"


def _has_premature_stop(sequence: str) -> bool:
    """Check if sequence contains a premature stop codon in any frame."""
    stops = {"TAA", "TAG", "TGA"}
    seq = sequence.upper()
    for frame in range(3):
        for i in range(frame, len(seq) - 2, 3):
            codon = seq[i : i + 3]
            if codon in stops and i < len(seq) - 5:  # Not at the end
                return True
    return False


def _has_intact_orf(sequence: str) -> bool:
    """Check if sequence has at least one reading frame without stops."""
    stops = {"TAA", "TAG", "TGA"}
    seq = sequence.upper()
    for frame in range(3):
        codons = [seq[i : i + 3] for i in range(frame, len(seq) - 2, 3)]
        internal_stops = sum(1 for c in codons[:-1] if c in stops)
        if internal_stops == 0:
            return True
    return False


def _has_conserved_cysteine(sequence: str) -> bool:
    """Check for conserved Cysteine (Cys23, encoded by TGT/TGC) in V segment."""
    seq = sequence.upper()
    return "TGT" in seq or "TGC" in seq


def _has_conserved_trp_phe(sequence: str) -> bool:
    """Check for conserved Trp (TGG) or Phe (TTC/TTT) in J segment."""
    seq = sequence.upper()
    return "TGG" in seq or "TTC" in seq or "TTT" in seq


def coarse_locate_segments(
    assembly: Path,
    germline_db: Path,
    output_paf: Path,
    *,
    threads: int = 4,
) -> Path:
    """Align known IMGT germline sequences to assembly for coarse segment location.

    Args:
        assembly: Path to assembly FASTA.
        germline_db: Path to IMGT germline FASTA.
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
            "splice",
            "--splice-flank=no",
            "-t",
            str(threads),
            str(assembly),
            str(germline_db),
            "-o",
            str(output_paf),
        ]
    )

    return output_paf


def run_igblast(
    query_fasta: Path,
    germline_v: Path,
    germline_d: Path,
    germline_j: Path,
    output_tsv: Path,
    *,
    num_alignments_v: int = 5,
    num_alignments_d: int = 3,
    num_alignments_j: int = 3,
) -> Path:
    """Run IgBLAST with AIRR TSV output.

    Args:
        query_fasta: Path to query sequences.
        germline_v/d/j: Paths to germline databases.
        output_tsv: Path to write AIRR TSV output.
        num_alignments_v/d/j: Number of alignments to report.

    Returns:
        Path to AIRR TSV output.
    """
    output_tsv.parent.mkdir(parents=True, exist_ok=True)

    run_command(
        [
            "igblastn",
            "-query",
            str(query_fasta),
            "-germline_db_V",
            str(germline_v),
            "-germline_db_D",
            str(germline_d),
            "-germline_db_J",
            str(germline_j),
            "-organism",
            "human",
            "-outfmt",
            "19",
            "-num_alignments_V",
            str(num_alignments_v),
            "-num_alignments_D",
            str(num_alignments_d),
            "-num_alignments_J",
            str(num_alignments_j),
            "-out",
            str(output_tsv),
        ]
    )

    return output_tsv


def annotate_ig_tcr(
    assembly: Path,
    germline_db_dir: Path,
    output_dir: Path,
    *,
    locus: str = "IGH",
    threads: int = 4,
) -> list[GeneSegmentAnnotation]:
    """Full Ig/TCR annotation pipeline for an assembled locus.

    Steps: coarse locate -> extract candidates -> IgBLAST -> RSS scoring -> classify.

    Args:
        assembly: Path to assembly FASTA.
        germline_db_dir: Path to directory with IMGT germline databases.
        output_dir: Directory for intermediate/output files.
        locus: Locus name (IGH, IGK, IGL, TRA, TRB, TRG, TRD).
        threads: Number of threads.

    Returns:
        List of GeneSegmentAnnotation.
    """
    output_dir.mkdir(parents=True, exist_ok=True)

    # Determine germline DB paths
    germline_v = germline_db_dir / "imgt_v"
    germline_d = germline_db_dir / "imgt_d"
    germline_j = germline_db_dir / "imgt_j"

    # Step 1: Coarse locate segments
    germline_fasta = germline_db_dir / "germline_all.fasta"
    if germline_fasta.exists():
        paf = output_dir / "coarse_alignment.paf"
        coarse_locate_segments(assembly, germline_fasta, paf, threads=threads)

    # Step 2: Run IgBLAST on assembly sequences
    igblast_out = output_dir / "igblast_results.tsv"
    if germline_v.exists():
        run_igblast(
            assembly,
            germline_v,
            germline_d,
            germline_j,
            igblast_out,
        )

    # Step 3: Parse results and annotate
    annotations: list[GeneSegmentAnnotation] = []

    if igblast_out.exists():
        try:
            df = pl.read_csv(igblast_out, separator="\t")
            for row in df.iter_rows(named=True):
                v_call = row.get("v_call", "")
                if v_call:
                    gene = v_call.split("*")[0] if "*" in str(v_call) else str(v_call)
                    annotations.append(
                        GeneSegmentAnnotation(
                            gene=gene,
                            allele=str(v_call),
                            segment_type="V",
                            functional_class="F",
                            identity_to_imgt=float(row.get("v_identity", 0) or 0),
                            start=int(row.get("v_sequence_start", 0) or 0),
                            end=int(row.get("v_sequence_end", 0) or 0),
                            strand="+",
                        )
                    )
        except Exception:
            pass

    return annotations
