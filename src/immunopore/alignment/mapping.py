"""Reference alignment using minimap2."""

from __future__ import annotations

from pathlib import Path

from immunopore.utils.external import run_command, run_pipeline


def align_reads(
    reads: Path,
    reference: Path,
    output_bam: Path,
    *,
    threads: int = 8,
    preset: str = "map-ont",
) -> Path:
    """Align reads to reference with minimap2 and sort with samtools.

    Args:
        reads: Path to input FASTQ/FASTA.
        reference: Path to reference genome FASTA.
        output_bam: Path to write sorted BAM.
        threads: Number of threads.
        preset: minimap2 preset (map-ont, lr:hq, etc.).

    Returns:
        Path to the sorted, indexed BAM.
    """
    output_bam.parent.mkdir(parents=True, exist_ok=True)

    run_pipeline(
        [
            [
                "minimap2",
                "-ax",
                preset,
                "--eqx",
                "-Y",
                "--secondary=no",
                "-t",
                str(threads),
                str(reference),
                str(reads),
            ],
            [
                "samtools",
                "sort",
                "-@",
                str(threads),
                "-o",
                str(output_bam),
            ],
        ]
    )

    # Index the BAM
    run_command(["samtools", "index", "-@", str(threads), str(output_bam)])

    return output_bam


def align_contigs_to_reference(
    contigs: Path,
    reference: Path,
    output_paf: Path,
    *,
    threads: int = 4,
) -> Path:
    """Align assembled contigs to reference using asm20 preset.

    Args:
        contigs: Path to assembled contigs FASTA.
        reference: Path to reference genome FASTA.
        output_paf: Path to write PAF output.
        threads: Number of threads.

    Returns:
        Path to the PAF output file.
    """
    output_paf.parent.mkdir(parents=True, exist_ok=True)

    run_command(
        [
            "minimap2",
            "-x",
            "asm20",
            "-t",
            str(threads),
            "--eqx",
            str(reference),
            str(contigs),
            "-o",
            str(output_paf),
        ]
    )

    return output_paf
