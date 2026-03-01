"""Barcode demultiplexing and sample sheet handling."""

from __future__ import annotations

from pathlib import Path
from typing import Any

import yaml
from pydantic import BaseModel, Field

from immunopore.utils.external import run_command


class SampleEntry(BaseModel):
    """A single sample in a sample sheet."""

    name: str
    barcode: str
    metadata: dict[str, str] = Field(default_factory=dict)


class SampleSheet(BaseModel):
    """A sample sheet mapping barcodes to samples."""

    samples: list[SampleEntry]

    @classmethod
    def from_yaml(cls, path: Path) -> SampleSheet:
        """Parse a sample sheet from YAML."""
        with open(path) as f:
            data: dict[str, Any] = yaml.safe_load(f)
        return cls.model_validate(data)

    @classmethod
    def from_csv(cls, path: Path) -> SampleSheet:
        """Parse a sample sheet from CSV."""
        import csv

        samples: list[dict[str, Any]] = []
        with open(path) as f:
            reader = csv.DictReader(f)
            for row in reader:
                entry: dict[str, Any] = {
                    "name": row["name"],
                    "barcode": row["barcode"],
                }
                metadata = {k: v for k, v in row.items() if k not in ("name", "barcode")}
                if metadata:
                    entry["metadata"] = metadata
                samples.append(entry)
        return cls(samples=samples)

    @classmethod
    def load(cls, path: Path) -> SampleSheet:
        """Load a sample sheet from YAML or CSV based on extension."""
        suffix = path.suffix.lower()
        if suffix in (".yaml", ".yml"):
            return cls.from_yaml(path)
        elif suffix == ".csv":
            return cls.from_csv(path)
        else:
            raise ValueError(f"Unsupported sample sheet format: {suffix}")

    def get_barcode_map(self) -> dict[str, str]:
        """Return a mapping of barcode -> sample name."""
        return {s.barcode: s.name for s in self.samples}

    def validate_barcodes(self, available_barcodes: set[str]) -> list[str]:
        """Check for barcodes in the sample sheet not found in the data.

        Returns:
            List of missing barcode names.
        """
        sheet_barcodes = {s.barcode for s in self.samples}
        return sorted(sheet_barcodes - available_barcodes)


def catalog_pre_demuxed(input_dir: Path) -> dict[str, Path]:
    """Map barcode names to existing per-barcode FASTQ files.

    Looks for files named like barcode01.fastq, barcode01.fastq.gz,
    or in subdirectories named barcode01/.

    Args:
        input_dir: Directory containing demuxed FASTQ files.

    Returns:
        Dict mapping barcode name to FASTQ file path.
    """
    catalog: dict[str, Path] = {}

    for fq in sorted(input_dir.glob("*.fastq*")):
        barcode = fq.stem.split(".")[0]
        catalog[barcode] = fq

    for subdir in sorted(input_dir.iterdir()):
        if subdir.is_dir() and subdir.name.startswith("barcode"):
            fqs = list(subdir.glob("*.fastq*"))
            if fqs:
                catalog[subdir.name] = fqs[0]

    return catalog


def run_dorado_demux(
    input_bam: Path,
    output_dir: Path,
    *,
    kit: str = "SQK-NBD114-24",
    threads: int = 4,
) -> Path:
    """Run dorado demux on an unaligned BAM.

    Args:
        input_bam: Path to unaligned BAM.
        output_dir: Directory to write demuxed BAMs.
        kit: Barcode kit name.
        threads: Number of threads.

    Returns:
        Path to the output directory.
    """
    output_dir.mkdir(parents=True, exist_ok=True)
    run_command(
        [
            "dorado",
            "demux",
            "--kit-name",
            kit,
            "--output-dir",
            str(output_dir),
            "--threads",
            str(threads),
            str(input_bam),
        ]
    )
    return output_dir
