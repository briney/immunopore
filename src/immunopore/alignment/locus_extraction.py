"""Extract reads mapping to target loci."""

from __future__ import annotations

from pathlib import Path

import pysam

from immunopore.config import LocusConfig
from immunopore.models import LocusExtractionResult
from immunopore.utils.io import write_fastq


def extract_locus_reads(
    bam_path: Path,
    locus_name: str,
    locus_config: LocusConfig,
    output_dir: Path,
    *,
    flank_size: int = 50000,
    haplotype: int | None = None,
) -> LocusExtractionResult:
    """Extract reads mapping to a specific locus with flank padding.

    Args:
        bam_path: Path to sorted, indexed BAM.
        locus_name: Name of the locus (e.g., "IGH").
        locus_config: Locus coordinate configuration.
        output_dir: Directory to write output files.
        flank_size: Padding in bp on each side of the locus.
        haplotype: If set, only extract reads with this HP tag value.

    Returns:
        LocusExtractionResult with extracted read count and file paths.
    """
    output_dir.mkdir(parents=True, exist_ok=True)

    suffix = f"_hp{haplotype}" if haplotype is not None else ""
    out_bam_path = output_dir / f"{locus_name}{suffix}.bam"
    out_fq_path = output_dir / f"{locus_name}{suffix}.fastq"

    chrom = locus_config.chrom
    start = max(0, locus_config.start - flank_size)
    end = locus_config.end + flank_size

    records: list[tuple[str, str, str]] = []

    with pysam.AlignmentFile(str(bam_path), "rb") as bam_in:
        with pysam.AlignmentFile(str(out_bam_path), "wb", header=bam_in.header) as bam_out:
            try:
                for read in bam_in.fetch(chrom, start, end):
                    # Filter by haplotype if requested
                    if haplotype is not None:
                        hp_tag = read.get_tag("HP") if read.has_tag("HP") else None
                        if hp_tag != haplotype:
                            continue

                    bam_out.write(read)

                    if read.query_sequence and read.query_qualities is not None:
                        qual_str = "".join(chr(q + 33) for q in read.query_qualities)
                        records.append((read.query_name or "", read.query_sequence, qual_str))
            except ValueError:
                # Chromosome not found in BAM
                pass

    write_fastq(records, out_fq_path)

    # Index the output BAM
    pysam.sort("-o", str(out_bam_path) + ".tmp", str(out_bam_path))
    import shutil

    shutil.move(str(out_bam_path) + ".tmp", str(out_bam_path))
    pysam.index(str(out_bam_path))

    return LocusExtractionResult(
        locus=locus_name,
        reads_extracted=len(records),
        output_bam=out_bam_path,
        output_fastq=out_fq_path,
        haplotype=haplotype,
    )


def extract_all_loci(
    bam_path: Path,
    loci: dict[str, LocusConfig],
    output_dir: Path,
    *,
    flank_size: int = 50000,
    haplotypes: list[int] | None = None,
) -> list[LocusExtractionResult]:
    """Extract reads for all configured loci.

    Args:
        bam_path: Path to sorted, indexed BAM.
        loci: Dict of locus name to LocusConfig.
        output_dir: Base output directory.
        flank_size: Padding in bp on each side.
        haplotypes: If set, extract separately for each haplotype.

    Returns:
        List of LocusExtractionResult.
    """
    results: list[LocusExtractionResult] = []

    for locus_name, locus_config in loci.items():
        if haplotypes:
            for hp in haplotypes:
                result = extract_locus_reads(
                    bam_path,
                    locus_name,
                    locus_config,
                    output_dir,
                    flank_size=flank_size,
                    haplotype=hp,
                )
                results.append(result)
        else:
            result = extract_locus_reads(
                bam_path,
                locus_name,
                locus_config,
                output_dir,
                flank_size=flank_size,
            )
            results.append(result)

    return results
