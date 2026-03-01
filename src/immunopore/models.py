"""Pydantic v2 data models for all pipeline stages."""

from __future__ import annotations

from enum import Enum
from pathlib import Path
from typing import Literal

from pydantic import BaseModel, Field

# ---------------------------------------------------------------------------
# Read-level models
# ---------------------------------------------------------------------------


class ReadRecord(BaseModel):
    """A single sequencing read."""

    read_id: str
    length: int
    mean_quality: float
    barcode: str | None = None


class ReadStats(BaseModel):
    """Aggregate statistics for a set of reads."""

    total_reads: int
    total_bases: int
    n50: int
    n90: int
    mean_length: float
    median_length: float
    mean_quality: float
    median_quality: float
    reads_by_barcode: dict[str, int] = Field(default_factory=dict)

    model_config = {"arbitrary_types_allowed": True}


# ---------------------------------------------------------------------------
# QC models
# ---------------------------------------------------------------------------


class FilteringResult(BaseModel):
    """Results of read filtering."""

    reads_input: int
    reads_passed: int
    rejected_too_short: int = 0
    rejected_too_long: int = 0
    rejected_low_quality: int = 0
    rejected_chimeric: int = 0


class CorrectionStats(BaseModel):
    """Statistics from error correction."""

    method: str
    reads_input: int
    reads_output: int
    mean_quality_before: float
    mean_quality_after: float


# ---------------------------------------------------------------------------
# Alignment models
# ---------------------------------------------------------------------------


class LocusExtractionResult(BaseModel):
    """Result of extracting reads for one locus."""

    locus: str
    reads_extracted: int
    output_bam: Path | None = None
    output_fastq: Path | None = None
    haplotype: int | None = None


# ---------------------------------------------------------------------------
# Assembly models
# ---------------------------------------------------------------------------


class AssemblyResult(BaseModel):
    """Result of assembling one locus/haplotype."""

    locus: str
    haplotype: int | None = None
    contigs_fasta: Path | None = None
    num_contigs: int = 0
    total_length: int = 0
    n50: int = 0
    assembler: str = "flye"


class AssemblyMetrics(BaseModel):
    """Quality metrics for an assembly."""

    locus: str
    haplotype: int | None = None
    num_contigs: int = 0
    total_length: int = 0
    expected_length: int = 0
    completeness: float = 0.0
    n50: int = 0
    largest_contig: int = 0
    num_gaps: int = 0
    total_gap_length: int = 0
    qv_estimate: float = 0.0
    misassembly_flags: int = 0


# ---------------------------------------------------------------------------
# Annotation models
# ---------------------------------------------------------------------------


class RSSAnnotation(BaseModel):
    """Recombination signal sequence annotation."""

    heptamer: str
    heptamer_score: float
    nonamer: str
    nonamer_score: float
    spacer_length: int
    spacer_quality: float
    rss_type: Literal["12-RSS", "23-RSS"]


class GeneSegmentAnnotation(BaseModel):
    """Annotation for a single V/D/J/C gene segment."""

    gene: str
    allele: str
    segment_type: Literal["V", "D", "J", "C"]
    functional_class: Literal["F", "ORF", "P"]
    identity_to_imgt: float
    start: int
    end: int
    strand: Literal["+", "-"]
    rss: RSSAnnotation | None = None


# ---------------------------------------------------------------------------
# Novel allele models
# ---------------------------------------------------------------------------


class NoveltyLevel(str, Enum):
    """Level of novelty for an allele call."""

    KNOWN = "known"
    NOVEL_ALLELE = "novel_allele"
    NOVEL_GENE = "novel_gene"
    STRUCTURAL_VARIANT = "structural_variant"


class Variant(BaseModel):
    """A single variant relative to a reference allele."""

    position: int
    ref: str
    alt: str
    variant_type: Literal["SNV", "insertion", "deletion"]


class NovelAlleleCall(BaseModel):
    """A novel allele call with supporting evidence."""

    gene: str
    closest_imgt_allele: str
    novelty_level: NoveltyLevel
    variants: list[Variant] = Field(default_factory=list)
    confidence_score: float = 0.0
    functional_class: Literal["F", "ORF", "P"] = "F"
    rss_annotation: RSSAnnotation | None = None
    supporting_reads: int = 0
    coverage_at_variants: list[int] = Field(default_factory=list)
    provisional_name: str = ""


# ---------------------------------------------------------------------------
# HLA / KIR models
# ---------------------------------------------------------------------------


class HLATypingResult(BaseModel):
    """HLA typing result for a single gene."""

    gene: str
    allele1: str
    allele2: str | None = None
    resolution_fields: int = 2
    confidence: float = 0.0


class KIRHaplotypeResult(BaseModel):
    """KIR haplotype result."""

    present_genes: list[str] = Field(default_factory=list)
    framework: Literal["A", "B", "unknown"] = "unknown"
    allele_calls: dict[str, str] = Field(default_factory=dict)


# ---------------------------------------------------------------------------
# Reporting models
# ---------------------------------------------------------------------------


class SampleReport(BaseModel):
    """Aggregated results for a single sample."""

    sample_id: str
    barcode: str | None = None
    total_reads: int = 0
    reads_passing_qc: int = 0
    reads_per_locus: dict[str, int] = Field(default_factory=dict)
    assembly_metrics: dict[str, AssemblyMetrics] = Field(default_factory=dict)
    hla_types: dict[str, HLATypingResult] = Field(default_factory=dict)
    kir_haplotypes: list[KIRHaplotypeResult] = Field(default_factory=list)
    novel_alleles: list[NovelAlleleCall] = Field(default_factory=list)
    gene_segments: list[GeneSegmentAnnotation] = Field(default_factory=list)

    model_config = {"arbitrary_types_allowed": True}
