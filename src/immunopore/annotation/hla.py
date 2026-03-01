"""HLA typing from assembled contigs."""

from __future__ import annotations

from pathlib import Path

from immunopore.models import HLATypingResult
from immunopore.utils.external import run_command
from immunopore.utils.io import read_fasta, write_fasta

HLA_GENES = [
    "HLA-A",
    "HLA-B",
    "HLA-C",
    "HLA-DRB1",
    "HLA-DRB3",
    "HLA-DRB4",
    "HLA-DRB5",
    "HLA-DQA1",
    "HLA-DQB1",
    "HLA-DPA1",
    "HLA-DPB1",
]


def extract_hla_gene_sequences(
    assembly: Path,
    gff_path: Path,
    output_dir: Path,
    *,
    genes: list[str] | None = None,
) -> dict[str, Path]:
    """Extract HLA gene sequences from assembly using Liftoff GFF coordinates.

    Args:
        assembly: Path to assembly FASTA.
        gff_path: Path to Liftoff GFF3 output.
        output_dir: Directory to write per-gene FASTA files.
        genes: List of HLA gene names to extract. Defaults to HLA_GENES.

    Returns:
        Dict mapping gene name to extracted FASTA path.
    """
    output_dir.mkdir(parents=True, exist_ok=True)
    target_genes = genes or HLA_GENES

    # Parse GFF for gene coordinates
    gene_coords: dict[str, list[tuple[str, int, int, str]]] = {}
    with open(gff_path) as f:
        for line in f:
            if line.startswith("#"):
                continue
            fields = line.strip().split("\t")
            if len(fields) < 9 or fields[2] != "gene":
                continue
            attrs = dict(item.split("=", 1) for item in fields[8].split(";") if "=" in item)
            gene_name = attrs.get("gene_name", attrs.get("Name", ""))
            if gene_name in target_genes:
                gene_coords[gene_name] = gene_coords.get(gene_name, [])
                gene_coords[gene_name].append(
                    (fields[0], int(fields[3]), int(fields[4]), fields[6])
                )

    # Extract sequences from assembly
    assembly_seqs = dict(read_fasta(assembly))
    extracted: dict[str, Path] = {}

    for gene_name, coords_list in gene_coords.items():
        records: list[tuple[str, str]] = []
        for seqid, start, end, strand in coords_list:
            if seqid in assembly_seqs:
                seq = assembly_seqs[seqid][start - 1 : end]
                if strand == "-":
                    from immunopore.assembly.scaffolding import _reverse_complement

                    seq = _reverse_complement(seq)
                records.append((f"{gene_name}_{seqid}:{start}-{end}", seq))

        if records:
            out_path = output_dir / f"{gene_name}.fasta"
            write_fasta(records, out_path)
            extracted[gene_name] = out_path

    return extracted


def type_hla_gene(
    gene_fasta: Path,
    hla_db: Path,
    gene_name: str,
    *,
    threads: int = 4,
) -> HLATypingResult:
    """Type a single HLA gene by aligning to IPD-IMGT/HLA database.

    Args:
        gene_fasta: Path to extracted gene sequence FASTA.
        hla_db: Path to IPD-IMGT/HLA reference FASTA.
        gene_name: HLA gene name.
        threads: Number of threads.

    Returns:
        HLATypingResult with allele calls.
    """
    import tempfile

    with tempfile.TemporaryDirectory() as tmpdir:
        paf_path = Path(tmpdir) / "hla_align.paf"

        run_command(
            [
                "minimap2",
                "-x",
                "asm20",
                "-c",
                "--eqx",
                "-N",
                "5",
                "-t",
                str(threads),
                str(hla_db),
                str(gene_fasta),
                "-o",
                str(paf_path),
            ]
        )

        # Parse PAF to find best matches
        from immunopore.utils.io import parse_paf

        df = parse_paf(paf_path)

    if df.is_empty():
        return HLATypingResult(gene=gene_name, allele1="unresolved", confidence=0.0)

    # Sort by residue matches to find best alleles
    sorted_df = df.sort("residue_matches", descending=True)
    rows = sorted_df.head(2).to_dicts()

    allele1 = str(rows[0]["target_name"]) if rows else "unresolved"
    allele2 = str(rows[1]["target_name"]) if len(rows) > 1 else None
    confidence = (
        float(rows[0]["residue_matches"]) / float(rows[0]["alignment_block_length"])
        if rows
        else 0.0
    )

    # Count resolution fields
    fields = allele1.count(":") + 1 if ":" in allele1 else 1

    return HLATypingResult(
        gene=gene_name,
        allele1=allele1,
        allele2=allele2,
        resolution_fields=fields,
        confidence=confidence,
    )


def type_all_hla(
    assembly: Path,
    gff_path: Path,
    hla_db: Path,
    output_dir: Path,
    *,
    threads: int = 4,
) -> dict[str, HLATypingResult]:
    """Type all HLA genes from an assembly.

    Args:
        assembly: Path to assembly FASTA.
        gff_path: Path to Liftoff GFF3 output.
        hla_db: Path to IPD-IMGT/HLA reference.
        output_dir: Working directory.
        threads: Number of threads.

    Returns:
        Dict mapping gene name to HLATypingResult.
    """
    extracted = extract_hla_gene_sequences(assembly, gff_path, output_dir / "hla_genes")

    results: dict[str, HLATypingResult] = {}
    for gene_name, gene_fasta in extracted.items():
        results[gene_name] = type_hla_gene(gene_fasta, hla_db, gene_name, threads=threads)

    return results
