"""Haplotype phasing of reads using WhatsHap."""

from __future__ import annotations

from pathlib import Path

import pysam

from immunopore.utils.external import run_command, run_pipeline


def call_variants_pileup(
    bam_path: Path,
    reference: Path,
    output_vcf: Path,
    *,
    region: str | None = None,
    threads: int = 4,
) -> Path:
    """Call heterozygous variants using samtools mpileup and bcftools.

    Args:
        bam_path: Path to sorted, indexed BAM.
        reference: Path to reference FASTA.
        output_vcf: Path to write output VCF.
        region: Optional region string (e.g., "chr14:105586437-106879844").
        threads: Number of threads.

    Returns:
        Path to the output VCF.
    """
    output_vcf.parent.mkdir(parents=True, exist_ok=True)

    mpileup_cmd = [
        "bcftools",
        "mpileup",
        "-f",
        str(reference),
        "-q",
        "10",
        "-Q",
        "10",
    ]
    if region:
        mpileup_cmd.extend(["-r", region])
    mpileup_cmd.append(str(bam_path))

    call_cmd = [
        "bcftools",
        "call",
        "-mv",
        "--ploidy",
        "2",
        "-Oz",
        "-o",
        str(output_vcf),
    ]

    run_pipeline([mpileup_cmd, call_cmd])

    # Index the VCF
    run_command(["bcftools", "index", str(output_vcf)])

    return output_vcf


def phase_variants(
    vcf_path: Path,
    bam_path: Path,
    reference: Path,
    output_vcf: Path,
) -> Path:
    """Phase variants using WhatsHap.

    Args:
        vcf_path: Path to input VCF with variants.
        bam_path: Path to aligned BAM.
        reference: Path to reference FASTA.
        output_vcf: Path to write phased VCF.

    Returns:
        Path to the phased VCF.
    """
    output_vcf.parent.mkdir(parents=True, exist_ok=True)

    run_command(
        [
            "whatshap",
            "phase",
            "--reference",
            str(reference),
            "-o",
            str(output_vcf),
            str(vcf_path),
            str(bam_path),
        ]
    )

    return output_vcf


def haplotag_reads(
    phased_vcf: Path,
    bam_path: Path,
    reference: Path,
    output_bam: Path,
) -> Path:
    """Tag reads with haplotype information using WhatsHap.

    Args:
        phased_vcf: Path to phased VCF.
        bam_path: Path to aligned BAM.
        reference: Path to reference FASTA.
        output_bam: Path to write haplotagged BAM.

    Returns:
        Path to the haplotagged BAM.
    """
    output_bam.parent.mkdir(parents=True, exist_ok=True)

    run_command(
        [
            "whatshap",
            "haplotag",
            "--reference",
            str(reference),
            "-o",
            str(output_bam),
            str(phased_vcf),
            str(bam_path),
        ]
    )

    # Index the output BAM
    run_command(["samtools", "index", str(output_bam)])

    return output_bam


def split_by_haplotype(
    haplotagged_bam: Path,
    output_dir: Path,
    *,
    prefix: str = "reads",
) -> dict[str, Path]:
    """Split a haplotagged BAM into per-haplotype read sets.

    Args:
        haplotagged_bam: Path to haplotagged BAM (with HP tags).
        output_dir: Directory to write output FASTQs.
        prefix: Prefix for output file names.

    Returns:
        Dict mapping haplotype name to FASTQ path.
    """
    output_dir.mkdir(parents=True, exist_ok=True)

    hp1_records: list[tuple[str, str, str]] = []
    hp2_records: list[tuple[str, str, str]] = []
    unphased_records: list[tuple[str, str, str]] = []

    with pysam.AlignmentFile(str(haplotagged_bam), "rb") as bam:
        for read in bam.fetch(until_eof=True):
            if read.query_sequence is None or read.query_qualities is None:
                continue

            qual_str = "".join(chr(q + 33) for q in read.query_qualities)
            record = (read.query_name or "", read.query_sequence, qual_str)

            if read.has_tag("HP"):
                hp = read.get_tag("HP")
                if hp == 1:
                    hp1_records.append(record)
                elif hp == 2:
                    hp2_records.append(record)
                else:
                    unphased_records.append(record)
            else:
                unphased_records.append(record)

    from immunopore.utils.io import write_fastq

    result: dict[str, Path] = {}

    hp1_path = output_dir / f"{prefix}_hp1.fastq"
    write_fastq(hp1_records, hp1_path)
    result["hp1"] = hp1_path

    hp2_path = output_dir / f"{prefix}_hp2.fastq"
    write_fastq(hp2_records, hp2_path)
    result["hp2"] = hp2_path

    unphased_path = output_dir / f"{prefix}_unphased.fastq"
    write_fastq(unphased_records, unphased_path)
    result["unphased"] = unphased_path

    return result
