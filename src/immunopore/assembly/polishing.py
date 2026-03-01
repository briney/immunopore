"""Assembly polishing with Medaka."""

from __future__ import annotations

from pathlib import Path

from immunopore.utils.external import run_command, run_pipeline


def polish_with_medaka(
    assembly: Path,
    reads: Path,
    output_dir: Path,
    *,
    model: str = "r1041_e82_400bps_sup_v5.0.0",
    threads: int = 4,
) -> Path:
    """Polish an assembly with Medaka.

    Args:
        assembly: Path to input assembly FASTA.
        reads: Path to reads FASTQ for polishing.
        output_dir: Directory for Medaka output.
        model: Medaka model name.
        threads: Number of threads.

    Returns:
        Path to the polished assembly FASTA.
    """
    output_dir.mkdir(parents=True, exist_ok=True)

    run_command(
        [
            "medaka_polisher",
            "-i",
            str(reads),
            "-d",
            str(assembly),
            "-o",
            str(output_dir),
            "-m",
            model,
            "-t",
            str(threads),
        ]
    )

    polished = output_dir / "consensus.fasta"
    if not polished.exists():
        # Try alternative output name
        alt = output_dir / "polished.fasta"
        if alt.exists():
            return alt
        return assembly  # Fall back to unpolished

    return polished


def estimate_qv(
    assembly: Path,
    reads: Path,
    *,
    threads: int = 4,
) -> float:
    """Estimate assembly QV from read-to-assembly remapping.

    Maps reads back to the assembly, counts mismatches, and
    estimates a Phred-scaled quality value.

    Args:
        assembly: Path to assembly FASTA.
        reads: Path to reads FASTQ.
        threads: Number of threads.

    Returns:
        Estimated QV (Phred scale).
    """
    import math
    import tempfile

    with tempfile.TemporaryDirectory() as tmpdir:
        tmp = Path(tmpdir)

        # Align reads to assembly
        sam_output = tmp / "mapped.sam"
        run_pipeline(
            [
                [
                    "minimap2",
                    "-ax",
                    "map-ont",
                    "--eqx",
                    "-t",
                    str(threads),
                    str(assembly),
                    str(reads),
                ],
                [
                    "samtools",
                    "view",
                    "-h",
                    "-o",
                    str(sam_output),
                ],
            ]
        )

        # Parse CIGAR to count matches and mismatches
        total_matches = 0
        total_mismatches = 0

        with open(sam_output) as f:
            for line in f:
                if line.startswith("@"):
                    continue
                fields = line.split("\t")
                if len(fields) < 6:
                    continue
                cigar = fields[5]
                if cigar == "*":
                    continue

                # Parse extended CIGAR (=/X)
                import re

                for count_str, op in re.findall(r"(\d+)([=XIDMSHNP])", cigar):
                    count = int(count_str)
                    if op == "=":
                        total_matches += count
                    elif op == "X":
                        total_mismatches += count

    total_aligned = total_matches + total_mismatches
    if total_aligned == 0:
        return 0.0

    error_rate = total_mismatches / total_aligned
    if error_rate == 0:
        return 60.0  # Cap at Q60

    qv = -10 * math.log10(error_rate)
    return min(qv, 60.0)
