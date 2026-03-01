"""Pipeline configuration and defaults."""

from __future__ import annotations

from pathlib import Path
from typing import Any

import yaml
from pydantic import BaseModel, Field


class SublocusConfig(BaseModel):
    """Coordinates for a sublocus region."""

    start: int
    end: int


class LocusConfig(BaseModel):
    """Configuration for a single target locus."""

    chrom: str
    start: int
    end: int
    description: str = ""
    subloci: dict[str, SublocusConfig] = Field(default_factory=dict)

    @property
    def size(self) -> int:
        return self.end - self.start


class QCConfig(BaseModel):
    """QC and filtering parameters."""

    min_read_length: int = 1000
    max_read_length: int = 200000
    min_quality: int = 10
    min_quality_sup: int = 20


class ErrorCorrectionConfig(BaseModel):
    """Error correction parameters."""

    mode: str = "auto"
    herro_model: str | None = None
    canu_genome_size: str = "10m"


class AlignmentConfig(BaseModel):
    """Alignment parameters."""

    minimap2_preset: str = "map-ont"
    flank_size: int = 50000
    secondary: bool = False


class AssemblyConfig(BaseModel):
    """Assembly parameters."""

    assembler: str = "flye"
    flye_read_type: str = "nano-hq"
    min_overlap: int = 3000
    medaka_model: str = "r1041_e82_400bps_sup_v5.0.0"
    polish_rounds: int = 1


class AnnotationConfig(BaseModel):
    """Annotation parameters."""

    igblast_num_alignments_v: int = 5
    igblast_num_alignments_d: int = 3
    igblast_num_alignments_j: int = 3
    rss_min_score: float = 0.5


class NovelAllelesConfig(BaseModel):
    """Novel allele detection parameters."""

    min_confidence: float = 0.7
    min_read_support: int = 10
    min_identity_known: float = 1.0
    min_identity_novel_allele: float = 0.95
    min_identity_novel_gene: float = 0.80


class CoverageConfig(BaseModel):
    """Coverage reporting parameters."""

    thresholds: list[int] = Field(default_factory=lambda: [1, 5, 10, 20, 50])


class ReportingConfig(BaseModel):
    """Reporting output parameters."""

    html: bool = True
    json_output: bool = True
    airr_tsv: bool = True


class PipelineConfig(BaseModel):
    """Complete pipeline configuration."""

    threads: int = 8
    qc: QCConfig = Field(default_factory=QCConfig)
    error_correction: ErrorCorrectionConfig = Field(default_factory=ErrorCorrectionConfig)
    alignment: AlignmentConfig = Field(default_factory=AlignmentConfig)
    assembly: AssemblyConfig = Field(default_factory=AssemblyConfig)
    annotation: AnnotationConfig = Field(default_factory=AnnotationConfig)
    novel_alleles: NovelAllelesConfig = Field(default_factory=NovelAllelesConfig)
    coverage: CoverageConfig = Field(default_factory=CoverageConfig)
    reporting: ReportingConfig = Field(default_factory=ReportingConfig)
    loci: dict[str, LocusConfig] = Field(default_factory=dict)


def _load_yaml(path: Path) -> dict[str, Any]:
    """Load a YAML file and return its contents as a dict."""
    with open(path) as f:
        data: dict[str, Any] = yaml.safe_load(f) or {}
    return data


def _deep_merge(base: dict[str, Any], override: dict[str, Any]) -> dict[str, Any]:
    """Recursively merge override into base, returning a new dict."""
    merged = dict(base)
    for key, value in override.items():
        if key in merged and isinstance(merged[key], dict) and isinstance(value, dict):
            merged[key] = _deep_merge(merged[key], value)
        else:
            merged[key] = value
    return merged


def _get_package_config_dir() -> Path:
    """Get the path to the bundled configs directory."""
    # Navigate from src/immunopore/config.py -> project root -> configs/
    pkg_dir = Path(__file__).resolve().parent
    # Try source layout first (src/immunopore/ -> ../../configs/)
    configs_dir = pkg_dir.parent.parent / "configs"
    if configs_dir.is_dir():
        return configs_dir
    # Fallback: check relative to package
    alt = pkg_dir / "configs"
    if alt.is_dir():
        return alt
    return configs_dir


def load_config(user_config_path: str | None = None) -> PipelineConfig:
    """Load pipeline configuration, merging defaults with user overrides.

    Loads configs/default.yaml and configs/loci.yaml as the base,
    then merges any user-provided YAML overrides on top.
    """
    config_dir = _get_package_config_dir()

    # Load defaults
    defaults: dict[str, Any] = {}
    default_path = config_dir / "default.yaml"
    if default_path.exists():
        defaults = _load_yaml(default_path)

    # Load loci
    loci_path = config_dir / "loci.yaml"
    if loci_path.exists():
        loci_data = _load_yaml(loci_path)
        defaults["loci"] = loci_data.get("loci", {})

    # Apply user overrides
    if user_config_path is not None:
        user_data = _load_yaml(Path(user_config_path))
        defaults = _deep_merge(defaults, user_data)

    return PipelineConfig.model_validate(defaults)
