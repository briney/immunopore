"""Reference genome and database management."""

from __future__ import annotations

import hashlib
from dataclasses import dataclass
from pathlib import Path

from rich.console import Console

from immunopore.utils.external import run_command

console = Console()


@dataclass
class DatabaseSource:
    """A downloadable reference database."""

    name: str
    url: str
    filename: str
    checksum: str | None = None
    description: str = ""


DATABASE_SOURCES: dict[str, DatabaseSource] = {
    "imgt_v": DatabaseSource(
        name="IMGT V genes",
        url="https://www.imgt.org/download/GENE-DB/IMGTGENEDB-ReferenceSequences.fasta-nt-WithGaps-F+ORF+inframedP",
        filename="imgt_v_genes.fasta",
        description="IMGT/GENE-DB V/D/J/C germline sequences",
    ),
    "ipd_hla": DatabaseSource(
        name="IPD-IMGT/HLA",
        url="https://github.com/ANHIG/IMGTHLA/archive/refs/heads/Latest.tar.gz",
        filename="ipd_hla.tar.gz",
        description="IPD-IMGT/HLA database",
    ),
    "ipd_kir": DatabaseSource(
        name="IPD-KIR",
        url="https://github.com/ANHIG/IPDKIR/archive/refs/heads/Latest.tar.gz",
        filename="ipd_kir.tar.gz",
        description="IPD-KIR database",
    ),
}


def verify_reference(path: Path, expected_checksum: str | None = None) -> bool:
    """Verify a reference file exists and optionally check its SHA256 checksum."""
    if not path.exists():
        return False
    if expected_checksum is None:
        return True

    sha256 = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(8192), b""):
            sha256.update(chunk)
    return sha256.hexdigest() == expected_checksum


def build_minimap2_index(
    reference_fasta: Path,
    output_index: Path,
    *,
    preset: str = "map-ont",
    threads: int = 4,
) -> Path:
    """Build a minimap2 index for a reference."""
    run_command(
        [
            "minimap2",
            "-x",
            preset,
            "-t",
            str(threads),
            "-d",
            str(output_index),
            str(reference_fasta),
        ]
    )
    return output_index


def build_igblast_db(
    fasta_path: Path,
    output_dir: Path,
    *,
    db_type: str = "V",
    molecule: str = "nucl",
) -> Path:
    """Build an IgBLAST database from a FASTA file."""
    output_dir.mkdir(parents=True, exist_ok=True)
    db_name = output_dir / f"imgt_{db_type.lower()}"

    run_command(
        [
            "makeblastdb",
            "-in",
            str(fasta_path),
            "-dbtype",
            molecule,
            "-out",
            str(db_name),
            "-parse_seqids",
        ]
    )
    return db_name


def download_database(
    source: DatabaseSource,
    output_dir: Path,
    *,
    overwrite: bool = False,
) -> Path:
    """Download a database file."""
    import urllib.request

    output_dir.mkdir(parents=True, exist_ok=True)
    output_path = output_dir / source.filename

    if output_path.exists() and not overwrite:
        if verify_reference(output_path, source.checksum):
            console.print(f"  [green]{source.name}[/green] already exists and is valid")
            return output_path

    console.print(f"  Downloading {source.name}...")
    urllib.request.urlretrieve(source.url, str(output_path))

    if source.checksum and not verify_reference(output_path, source.checksum):
        raise ValueError(f"Checksum mismatch for {source.name}")

    console.print(f"  [green]{source.name}[/green] downloaded successfully")
    return output_path


def setup_all_databases(
    output_dir: Path,
    *,
    imgt: bool = True,
    hla: bool = True,
    kir: bool = True,
) -> dict[str, Path]:
    """Download and set up all reference databases.

    Returns:
        Dict mapping database name to local path.
    """
    results: dict[str, Path] = {}

    if imgt:
        results["imgt"] = download_database(DATABASE_SOURCES["imgt_v"], output_dir / "imgt")

    if hla:
        results["hla"] = download_database(DATABASE_SOURCES["ipd_hla"], output_dir / "hla")

    if kir:
        results["kir"] = download_database(DATABASE_SOURCES["ipd_kir"], output_dir / "kir")

    return results
