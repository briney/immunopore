"""KIR haplotype annotation."""

from __future__ import annotations

from pathlib import Path
from typing import Literal

from immunopore.models import KIRHaplotypeResult
from immunopore.utils.external import run_command
from immunopore.utils.io import parse_paf

KIR_GENES = [
    "KIR2DL1",
    "KIR2DL2",
    "KIR2DL3",
    "KIR2DL4",
    "KIR2DL5A",
    "KIR2DL5B",
    "KIR2DS1",
    "KIR2DS2",
    "KIR2DS3",
    "KIR2DS4",
    "KIR2DS5",
    "KIR3DL1",
    "KIR3DL2",
    "KIR3DL3",
    "KIR3DS1",
    "KIR2DP1",
    "KIR3DP1",
]

# Framework genes present on all haplotypes
KIR_FRAMEWORK = {"KIR3DL3", "KIR3DP1", "KIR2DL4", "KIR3DL2"}

# Genes characteristic of haplotype A
KIR_HAPLOTYPE_A_MARKERS = {"KIR2DL1", "KIR2DL3", "KIR3DL1", "KIR2DS4"}

# Genes characteristic of haplotype B
KIR_HAPLOTYPE_B_MARKERS = {
    "KIR2DL2",
    "KIR2DL5A",
    "KIR2DL5B",
    "KIR2DS1",
    "KIR2DS2",
    "KIR2DS3",
    "KIR2DS5",
    "KIR3DS1",
}


def identify_present_kir_genes(
    assembly: Path,
    kir_db: Path,
    *,
    min_identity: float = 0.90,
    min_coverage: float = 0.50,
    threads: int = 4,
) -> list[str]:
    """Identify which KIR genes are present in an assembly.

    Args:
        assembly: Path to assembly FASTA.
        kir_db: Path to IPD-KIR reference FASTA.
        min_identity: Minimum alignment identity threshold.
        min_coverage: Minimum query coverage threshold.
        threads: Number of threads.

    Returns:
        List of present KIR gene names.
    """
    import tempfile

    with tempfile.TemporaryDirectory() as tmpdir:
        paf_path = Path(tmpdir) / "kir_align.paf"

        run_command(
            [
                "minimap2",
                "-x",
                "asm20",
                "-c",
                "--eqx",
                "-t",
                str(threads),
                str(assembly),
                str(kir_db),
                "-o",
                str(paf_path),
            ]
        )

        df = parse_paf(paf_path)

    if df.is_empty():
        return []

    # Filter by identity and coverage
    df = df.with_columns(
        [
            (df["residue_matches"] / df["alignment_block_length"]).alias("identity"),
            ((df["query_end"] - df["query_start"]) / df["query_length"]).alias("coverage"),
        ]
    )
    df = df.filter((df["identity"] >= min_identity) & (df["coverage"] >= min_coverage))

    # Extract gene names from query (IPD-KIR names)
    present: set[str] = set()
    for name in df["query_name"].to_list():
        for gene in KIR_GENES:
            if gene in str(name):
                present.add(gene)
                break

    return sorted(present)


def classify_kir_haplotype(present_genes: list[str]) -> Literal["A", "B", "unknown"]:
    """Classify KIR haplotype as A, B, or unknown.

    Args:
        present_genes: List of KIR genes present on this haplotype.

    Returns:
        "A", "B", or "unknown".
    """
    gene_set = set(present_genes)

    a_markers = gene_set & KIR_HAPLOTYPE_A_MARKERS
    b_markers = gene_set & KIR_HAPLOTYPE_B_MARKERS

    if len(b_markers) > len(a_markers):
        return "B"
    elif len(a_markers) > 0:
        return "A"
    else:
        return "unknown"


def annotate_kir(
    assembly_hp1: Path | None,
    assembly_hp2: Path | None,
    kir_db: Path,
    *,
    threads: int = 4,
) -> list[KIRHaplotypeResult]:
    """Annotate KIR haplotypes from phased assemblies.

    Args:
        assembly_hp1: Path to haplotype 1 assembly.
        assembly_hp2: Path to haplotype 2 assembly.
        kir_db: Path to IPD-KIR reference.
        threads: Number of threads.

    Returns:
        List of KIRHaplotypeResult (one per haplotype).
    """
    results: list[KIRHaplotypeResult] = []

    for assembly in [assembly_hp1, assembly_hp2]:
        if assembly is None or not assembly.exists():
            continue

        genes = identify_present_kir_genes(assembly, kir_db, threads=threads)
        framework = classify_kir_haplotype(genes)

        results.append(
            KIRHaplotypeResult(
                present_genes=genes,
                framework=framework,
            )
        )

    return results
