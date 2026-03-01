"""Fc receptor annotation."""

from __future__ import annotations

from pathlib import Path
from typing import Any

from immunopore.annotation.gene_annotation import parse_liftoff_gff
from immunopore.utils.io import read_fasta

FCGR_GENES = [
    "FCGR1A",
    "FCGR1B",
    "FCGR2A",
    "FCGR2B",
    "FCGR2C",
    "FCGR3A",
    "FCGR3B",
]

FCAR_GENES = ["FCAR"]
FCER_GENES = ["FCER1A", "FCER1G"]

# Known functional variants in Fc receptors
FCR_KNOWN_VARIANTS: dict[str, list[dict[str, str | int]]] = {
    "FCGR2A": [
        {
            "name": "H131R",
            "position": 131,
            "ref_aa": "H",
            "alt_aa": "R",
            "codon_ref": "CAT",
            "codon_alt": "CGT",
        },
    ],
    "FCGR3A": [
        {
            "name": "V158F",
            "position": 158,
            "ref_aa": "V",
            "alt_aa": "F",
            "codon_ref": "GTT",
            "codon_alt": "TTT",
        },
    ],
    "FCGR3B": [
        {
            "name": "NA1/NA2",
            "position": 0,
            "ref_aa": "",
            "alt_aa": "",
            "codon_ref": "",
            "codon_alt": "",
        },
    ],
}


def annotate_fcr(
    assembly: Path,
    gff_path: Path,
    output_dir: Path,
) -> dict[str, Any]:
    """Annotate Fc receptor genes from assembly.

    Identifies FcR genes via Liftoff GFF, extracts CDS,
    checks for known functional variants, and estimates CNV.

    Args:
        assembly: Path to assembly FASTA.
        gff_path: Path to Liftoff GFF3 output.
        output_dir: Working directory.

    Returns:
        Dict with FcR annotation results.
    """
    output_dir.mkdir(parents=True, exist_ok=True)

    # Parse GFF for FcR genes
    gff_df = parse_liftoff_gff(gff_path)

    all_fcr = set(FCGR_GENES + FCAR_GENES + FCER_GENES)

    results: dict[str, Any] = {
        "genes_found": [],
        "variant_calls": {},
        "copy_numbers": {},
    }

    if gff_df.is_empty():
        return results

    # Filter for FcR genes
    fcr_genes = gff_df.filter(
        gff_df["gene_name"].is_in(list(all_fcr)) & (gff_df["feature_type"] == "gene")
    )

    results["genes_found"] = fcr_genes["gene_name"].unique().to_list()

    # Count copies (for CNV detection)
    for gene in all_fcr:
        gene_rows = fcr_genes.filter(fcr_genes["gene_name"] == gene)
        results["copy_numbers"][gene] = len(gene_rows)

    # Check known variants in assembly
    assembly_seqs = dict(read_fasta(assembly))
    for gene, variants in FCR_KNOWN_VARIANTS.items():
        gene_rows = fcr_genes.filter(fcr_genes["gene_name"] == gene)
        if gene_rows.is_empty():
            continue

        row = gene_rows.row(0, named=True)
        seqid = row["seqid"]
        start = row["start"]
        end = row["end"]

        if seqid in assembly_seqs:
            gene_seq = assembly_seqs[seqid][start - 1 : end]
            variant_calls: list[dict[str, Any]] = []
            for var in variants:
                codon_ref = str(var["codon_ref"])
                codon_alt = str(var["codon_alt"])
                if codon_ref and codon_alt:
                    if codon_alt in gene_seq:
                        variant_calls.append(
                            {
                                "variant": var["name"],
                                "genotype": str(var["alt_aa"]),
                            }
                        )
                    elif codon_ref in gene_seq:
                        variant_calls.append(
                            {
                                "variant": var["name"],
                                "genotype": str(var["ref_aa"]),
                            }
                        )
            if variant_calls:
                results["variant_calls"][gene] = variant_calls

    return results
