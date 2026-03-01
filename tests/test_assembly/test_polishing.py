"""Tests for assembly polishing."""

from __future__ import annotations

import math
from pathlib import Path
from unittest.mock import patch


class TestPolishWithMedaka:
    @patch("immunopore.assembly.polishing.run_command")
    def test_medaka_command(self, mock_cmd, tmp_path: Path) -> None:  # type: ignore[no-untyped-def]
        from immunopore.assembly.polishing import polish_with_medaka

        assembly = tmp_path / "assembly.fasta"
        assembly.write_text(">ctg1\nACGTACGT\n")
        reads = tmp_path / "reads.fastq"
        reads.write_text("@r1\nACGT\n+\nIIII\n")
        out_dir = tmp_path / "medaka_out"
        out_dir.mkdir()

        # Create mock consensus output
        (out_dir / "consensus.fasta").write_text(">ctg1\nACGTACGT\n")

        result = polish_with_medaka(assembly, reads, out_dir, model="test_model")

        cmd = mock_cmd.call_args[0][0]
        assert cmd[0] == "medaka_polisher"
        assert "-m" in cmd
        assert result.name == "consensus.fasta"

    @patch("immunopore.assembly.polishing.run_command")
    def test_fallback_on_missing_output(self, mock_cmd, tmp_path: Path) -> None:  # type: ignore[no-untyped-def]
        from immunopore.assembly.polishing import polish_with_medaka

        assembly = tmp_path / "assembly.fasta"
        assembly.write_text(">ctg1\nACGT\n")
        reads = tmp_path / "reads.fastq"
        reads.touch()
        out_dir = tmp_path / "medaka_out"

        result = polish_with_medaka(assembly, reads, out_dir)
        assert result == assembly

    @patch("immunopore.assembly.polishing.run_command")
    def test_alternative_output_name(self, mock_cmd, tmp_path: Path) -> None:  # type: ignore[no-untyped-def]
        from immunopore.assembly.polishing import polish_with_medaka

        assembly = tmp_path / "assembly.fasta"
        assembly.write_text(">ctg1\nACGT\n")
        reads = tmp_path / "reads.fastq"
        reads.touch()
        out_dir = tmp_path / "medaka_out"
        out_dir.mkdir()

        # No consensus.fasta but polished.fasta exists
        (out_dir / "polished.fasta").write_text(">ctg1\nACGTACGT\n")

        result = polish_with_medaka(assembly, reads, out_dir)
        assert result.name == "polished.fasta"

    @patch("immunopore.assembly.polishing.run_command")
    def test_default_model(self, mock_cmd, tmp_path: Path) -> None:  # type: ignore[no-untyped-def]
        from immunopore.assembly.polishing import polish_with_medaka

        assembly = tmp_path / "assembly.fasta"
        assembly.write_text(">ctg1\nACGT\n")
        reads = tmp_path / "reads.fastq"
        reads.touch()
        out_dir = tmp_path / "medaka_out"
        out_dir.mkdir()

        (out_dir / "consensus.fasta").write_text(">ctg1\nACGT\n")

        polish_with_medaka(assembly, reads, out_dir)

        cmd = mock_cmd.call_args[0][0]
        m_idx = cmd.index("-m")
        assert cmd[m_idx + 1] == "r1041_e82_400bps_sup_v5.0.0"

    @patch("immunopore.assembly.polishing.run_command")
    def test_custom_threads(self, mock_cmd, tmp_path: Path) -> None:  # type: ignore[no-untyped-def]
        from immunopore.assembly.polishing import polish_with_medaka

        assembly = tmp_path / "assembly.fasta"
        assembly.write_text(">ctg1\nACGT\n")
        reads = tmp_path / "reads.fastq"
        reads.touch()
        out_dir = tmp_path / "medaka_out"
        out_dir.mkdir()

        (out_dir / "consensus.fasta").write_text(">ctg1\nACGT\n")

        polish_with_medaka(assembly, reads, out_dir, threads=16)

        cmd = mock_cmd.call_args[0][0]
        t_idx = cmd.index("-t")
        assert cmd[t_idx + 1] == "16"

    @patch("immunopore.assembly.polishing.run_command")
    def test_creates_output_dir(self, mock_cmd, tmp_path: Path) -> None:  # type: ignore[no-untyped-def]
        from immunopore.assembly.polishing import polish_with_medaka

        assembly = tmp_path / "assembly.fasta"
        assembly.write_text(">ctg1\nACGT\n")
        reads = tmp_path / "reads.fastq"
        reads.touch()
        out_dir = tmp_path / "deep" / "nested" / "medaka"

        polish_with_medaka(assembly, reads, out_dir)
        assert out_dir.exists()


class TestEstimateQV:
    @patch("immunopore.assembly.polishing.run_pipeline")
    def test_perfect_alignment(self, mock_pipeline, tmp_path: Path) -> None:  # type: ignore[no-untyped-def]
        from immunopore.assembly.polishing import estimate_qv

        assembly = tmp_path / "assembly.fasta"
        assembly.write_text(">ctg1\nACGT\n")
        reads = tmp_path / "reads.fastq"
        reads.write_text("@r1\nACGT\n+\nIIII\n")

        # Mock the pipeline to write SAM with perfect matches
        def write_sam(*args, **kwargs):  # type: ignore[no-untyped-def]
            # Find the SAM output path from the command args
            cmds = args[0]
            for cmd in cmds:
                for i, item in enumerate(cmd):
                    if item == "-o" and i + 1 < len(cmd):
                        sam_path = cmd[i + 1]
                        Path(sam_path).write_text(
                            "@HD\tVN:1.6\n"
                            "@SQ\tSN:ctg1\tLN:4\n"
                            "r1\t0\tctg1\t1\t60\t100=\t*\t0\t0\tACGT\tIIII\n"
                        )
                        return

        mock_pipeline.side_effect = write_sam

        qv = estimate_qv(assembly, reads)

        assert qv == 60.0  # No errors -> capped at Q60

    @patch("immunopore.assembly.polishing.run_pipeline")
    def test_some_mismatches(self, mock_pipeline, tmp_path: Path) -> None:  # type: ignore[no-untyped-def]
        from immunopore.assembly.polishing import estimate_qv

        assembly = tmp_path / "assembly.fasta"
        assembly.write_text(">ctg1\nACGT\n")
        reads = tmp_path / "reads.fastq"
        reads.write_text("@r1\nACGT\n+\nIIII\n")

        def write_sam(*args, **kwargs):  # type: ignore[no-untyped-def]
            cmds = args[0]
            for cmd in cmds:
                for i, item in enumerate(cmd):
                    if item == "-o" and i + 1 < len(cmd):
                        sam_path = cmd[i + 1]
                        # 90 matches, 10 mismatches -> 10% error
                        Path(sam_path).write_text(
                            "@HD\tVN:1.6\n"
                            "r1\t0\tctg1\t1\t60\t90=10X\t*\t0\t0\tACGT\tIIII\n"
                        )
                        return

        mock_pipeline.side_effect = write_sam

        qv = estimate_qv(assembly, reads)

        expected = -10 * math.log10(10 / 100)
        assert qv == pytest.approx(expected)

    @patch("immunopore.assembly.polishing.run_pipeline")
    def test_no_aligned_reads(self, mock_pipeline, tmp_path: Path) -> None:  # type: ignore[no-untyped-def]
        from immunopore.assembly.polishing import estimate_qv

        assembly = tmp_path / "assembly.fasta"
        assembly.write_text(">ctg1\nACGT\n")
        reads = tmp_path / "reads.fastq"
        reads.write_text("@r1\nACGT\n+\nIIII\n")

        def write_sam(*args, **kwargs):  # type: ignore[no-untyped-def]
            cmds = args[0]
            for cmd in cmds:
                for i, item in enumerate(cmd):
                    if item == "-o" and i + 1 < len(cmd):
                        sam_path = cmd[i + 1]
                        # Only header, no alignments
                        Path(sam_path).write_text("@HD\tVN:1.6\n")
                        return

        mock_pipeline.side_effect = write_sam

        qv = estimate_qv(assembly, reads)

        assert qv == 0.0

    @patch("immunopore.assembly.polishing.run_pipeline")
    def test_unmapped_reads_skipped(self, mock_pipeline, tmp_path: Path) -> None:  # type: ignore[no-untyped-def]
        from immunopore.assembly.polishing import estimate_qv

        assembly = tmp_path / "assembly.fasta"
        assembly.write_text(">ctg1\nACGT\n")
        reads = tmp_path / "reads.fastq"
        reads.write_text("@r1\nACGT\n+\nIIII\n")

        def write_sam(*args, **kwargs):  # type: ignore[no-untyped-def]
            cmds = args[0]
            for cmd in cmds:
                for i, item in enumerate(cmd):
                    if item == "-o" and i + 1 < len(cmd):
                        sam_path = cmd[i + 1]
                        # Unmapped read (CIGAR = *)
                        Path(sam_path).write_text(
                            "@HD\tVN:1.6\n"
                            "r1\t4\t*\t0\t0\t*\t*\t0\t0\tACGT\tIIII\n"
                            "r2\t0\tctg1\t1\t60\t50=\t*\t0\t0\tACGT\tIIII\n"
                        )
                        return

        mock_pipeline.side_effect = write_sam

        qv = estimate_qv(assembly, reads)

        # Only the mapped read counts: 50 matches, 0 mismatches -> Q60
        assert qv == 60.0

    @patch("immunopore.assembly.polishing.run_pipeline")
    def test_multiple_reads(self, mock_pipeline, tmp_path: Path) -> None:  # type: ignore[no-untyped-def]
        from immunopore.assembly.polishing import estimate_qv

        assembly = tmp_path / "assembly.fasta"
        assembly.write_text(">ctg1\nACGT\n")
        reads = tmp_path / "reads.fastq"
        reads.write_text("@r1\nACGT\n+\nIIII\n")

        def write_sam(*args, **kwargs):  # type: ignore[no-untyped-def]
            cmds = args[0]
            for cmd in cmds:
                for i, item in enumerate(cmd):
                    if item == "-o" and i + 1 < len(cmd):
                        sam_path = cmd[i + 1]
                        # Two reads: r1 has 1% error, r2 has 1% error
                        Path(sam_path).write_text(
                            "@HD\tVN:1.6\n"
                            "r1\t0\tctg1\t1\t60\t99=1X\t*\t0\t0\tACGT\tIIII\n"
                            "r2\t0\tctg1\t1\t60\t99=1X\t*\t0\t0\tACGT\tIIII\n"
                        )
                        return

        mock_pipeline.side_effect = write_sam

        qv = estimate_qv(assembly, reads)

        # 198 matches, 2 mismatches -> error rate 2/200 = 0.01
        expected = -10 * math.log10(0.01)
        assert qv == pytest.approx(expected)

    @patch("immunopore.assembly.polishing.run_pipeline")
    def test_cigar_with_indels(self, mock_pipeline, tmp_path: Path) -> None:  # type: ignore[no-untyped-def]
        from immunopore.assembly.polishing import estimate_qv

        assembly = tmp_path / "assembly.fasta"
        assembly.write_text(">ctg1\nACGT\n")
        reads = tmp_path / "reads.fastq"
        reads.write_text("@r1\nACGT\n+\nIIII\n")

        def write_sam(*args, **kwargs):  # type: ignore[no-untyped-def]
            cmds = args[0]
            for cmd in cmds:
                for i, item in enumerate(cmd):
                    if item == "-o" and i + 1 < len(cmd):
                        sam_path = cmd[i + 1]
                        # CIGAR with indels (I and D are ignored in QV calc)
                        Path(sam_path).write_text(
                            "@HD\tVN:1.6\n"
                            "r1\t0\tctg1\t1\t60\t50=2I3D50=\t*\t0\t0\tACGT\tIIII\n"
                        )
                        return

        mock_pipeline.side_effect = write_sam

        qv = estimate_qv(assembly, reads)

        # 100 matches, 0 mismatches -> Q60
        assert qv == 60.0

    @patch("immunopore.assembly.polishing.run_pipeline")
    def test_short_fields_skipped(self, mock_pipeline, tmp_path: Path) -> None:  # type: ignore[no-untyped-def]
        from immunopore.assembly.polishing import estimate_qv

        assembly = tmp_path / "assembly.fasta"
        assembly.write_text(">ctg1\nACGT\n")
        reads = tmp_path / "reads.fastq"
        reads.write_text("@r1\nACGT\n+\nIIII\n")

        def write_sam(*args, **kwargs):  # type: ignore[no-untyped-def]
            cmds = args[0]
            for cmd in cmds:
                for i, item in enumerate(cmd):
                    if item == "-o" and i + 1 < len(cmd):
                        sam_path = cmd[i + 1]
                        Path(sam_path).write_text(
                            "@HD\tVN:1.6\n"
                            "short_line\n"  # Less than 6 fields
                            "r1\t0\tctg1\t1\t60\t100=\t*\t0\t0\tACGT\tIIII\n"
                        )
                        return

        mock_pipeline.side_effect = write_sam

        qv = estimate_qv(assembly, reads)
        assert qv == 60.0


import pytest  # noqa: E402
