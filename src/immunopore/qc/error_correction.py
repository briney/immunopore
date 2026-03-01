"""ONT read error correction wrappers."""

from __future__ import annotations

import shutil
from pathlib import Path

from immunopore.models import CorrectionStats
from immunopore.utils.external import run_command
from immunopore.utils.io import mean_phred, read_fastq


def select_correction_method(
    *,
    duplex: bool = False,
    mode: str = "auto",
) -> str:
    """Select the appropriate error correction method.

    Args:
        duplex: Whether reads are duplex (already high quality).
        mode: User-requested mode (auto, herro, canu, skip).

    Returns:
        Correction method name: "skip", "herro", or "canu".
    """
    if mode == "skip" or duplex:
        return "skip"
    if mode == "herro":
        return "herro"
    if mode == "canu":
        return "canu"

    # Auto mode: prefer herro if available
    if shutil.which("herro") is not None:
        return "herro"
    if shutil.which("canu") is not None:
        return "canu"
    return "skip"


def run_herro(
    input_fastq: Path,
    output_fastq: Path,
    *,
    threads: int = 4,
    model: str | None = None,
) -> CorrectionStats:
    """Run HERRO error correction.

    Args:
        input_fastq: Path to input FASTQ.
        output_fastq: Path to write corrected FASTQ.
        threads: Number of threads.
        model: HERRO model path (optional).

    Returns:
        CorrectionStats with before/after quality.
    """
    # Compute pre-correction quality
    qualities_before = [mean_phred(q) for _, _, q in read_fastq(input_fastq)]
    reads_input = len(qualities_before)
    mean_q_before = sum(qualities_before) / len(qualities_before) if qualities_before else 0.0

    # Build overlap PAF
    overlap_paf = output_fastq.parent / "overlaps.paf"
    run_command(
        [
            "minimap2",
            "-x",
            "ava-ont",
            "-t",
            str(threads),
            str(input_fastq),
            str(input_fastq),
            "-o",
            str(overlap_paf),
        ]
    )

    # Run HERRO
    cmd = [
        "herro",
        "inference",
        "--read-alns",
        str(overlap_paf),
        "--reads",
        str(input_fastq),
        "--out-fastq",
        str(output_fastq),
        "--threads",
        str(threads),
    ]
    if model:
        cmd.extend(["--model", model])
    run_command(cmd)

    # Compute post-correction quality
    qualities_after = [mean_phred(q) for _, _, q in read_fastq(output_fastq)]
    reads_output = len(qualities_after)
    mean_q_after = sum(qualities_after) / len(qualities_after) if qualities_after else 0.0

    return CorrectionStats(
        method="herro",
        reads_input=reads_input,
        reads_output=reads_output,
        mean_quality_before=mean_q_before,
        mean_quality_after=mean_q_after,
    )


def run_canu_correct(
    input_fastq: Path,
    output_fastq: Path,
    *,
    genome_size: str = "10m",
    threads: int = 4,
) -> CorrectionStats:
    """Run Canu overlap-based error correction.

    Args:
        input_fastq: Path to input FASTQ.
        output_fastq: Path to write corrected FASTQ.
        genome_size: Estimated genome size for Canu.
        threads: Number of threads.

    Returns:
        CorrectionStats with before/after quality.
    """
    qualities_before = [mean_phred(q) for _, _, q in read_fastq(input_fastq)]
    reads_input = len(qualities_before)
    mean_q_before = sum(qualities_before) / len(qualities_before) if qualities_before else 0.0

    output_dir = output_fastq.parent / "canu_correction"
    output_dir.mkdir(parents=True, exist_ok=True)

    run_command(
        [
            "canu",
            "-correct",
            "-nanopore",
            str(input_fastq),
            f"genomeSize={genome_size}",
            "-d",
            str(output_dir),
            "-p",
            "corrected",
            f"maxThreads={threads}",
        ]
    )

    # Canu outputs corrected reads as .correctedReads.fasta.gz
    corrected = output_dir / "corrected.correctedReads.fasta.gz"
    if corrected.exists():
        # Convert to FASTQ (corrected reads don't have quality, assign Q30)
        from immunopore.utils.io import read_fasta
        from immunopore.utils.io import write_fastq as _write_fastq

        records = [(name, seq, "I" * len(seq)) for name, seq in read_fasta(corrected)]
        _write_fastq(records, output_fastq)
        reads_output = len(records)
        mean_q_after = 40.0  # Assigned quality
    else:
        reads_output = 0
        mean_q_after = 0.0

    return CorrectionStats(
        method="canu",
        reads_input=reads_input,
        reads_output=reads_output,
        mean_quality_before=mean_q_before,
        mean_quality_after=mean_q_after,
    )


def correct_reads(
    input_fastq: Path,
    output_fastq: Path,
    *,
    method: str = "auto",
    duplex: bool = False,
    threads: int = 4,
    herro_model: str | None = None,
    canu_genome_size: str = "10m",
) -> CorrectionStats:
    """Dispatch to the appropriate error correction method.

    Args:
        input_fastq: Path to input FASTQ.
        output_fastq: Path to write corrected FASTQ.
        method: Correction method (auto, herro, canu, skip).
        duplex: Whether reads are duplex.
        threads: Number of threads.
        herro_model: HERRO model path.
        canu_genome_size: Genome size for Canu.

    Returns:
        CorrectionStats describing the correction.
    """
    selected = select_correction_method(duplex=duplex, mode=method)

    if selected == "skip":
        # Copy input to output
        import shutil

        shutil.copy2(input_fastq, output_fastq)
        qualities = [mean_phred(q) for _, _, q in read_fastq(input_fastq)]
        mean_q = sum(qualities) / len(qualities) if qualities else 0.0
        return CorrectionStats(
            method="skip",
            reads_input=len(qualities),
            reads_output=len(qualities),
            mean_quality_before=mean_q,
            mean_quality_after=mean_q,
        )
    elif selected == "herro":
        return run_herro(input_fastq, output_fastq, threads=threads, model=herro_model)
    else:
        return run_canu_correct(
            input_fastq, output_fastq, genome_size=canu_genome_size, threads=threads
        )
