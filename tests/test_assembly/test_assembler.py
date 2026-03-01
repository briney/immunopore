"""Tests for assembly orchestration."""

from __future__ import annotations

from pathlib import Path
from unittest.mock import patch

from immunopore.assembly.assembler import _gfa_to_fasta, assemble_locus_flye, assemble_locus_hifiasm
from immunopore.utils.io import read_fasta, write_fasta


class TestAssembleLocus:
    @patch("immunopore.assembly.assembler.run_command")
    def test_flye_command(self, mock_cmd, tmp_path: Path) -> None:  # type: ignore[no-untyped-def]
        reads = tmp_path / "reads.fastq"
        reads.write_text("@r1\nACGT\n+\nIIII\n")
        out_dir = tmp_path / "flye_out"

        # Create mock output
        out_dir.mkdir()
        write_fasta([("contig_1", "ACGT" * 250)], out_dir / "assembly.fasta")

        result = assemble_locus_flye(
            reads, out_dir,
            genome_size="1m",
            read_type="nano-hq",
            threads=4,
        )

        cmd = mock_cmd.call_args[0][0]
        assert cmd[0] == "flye"
        assert "--nano-hq" in cmd
        assert result.num_contigs == 1
        assert result.assembler == "flye"

    @patch("immunopore.assembly.assembler.run_command")
    def test_hifiasm_command(self, mock_cmd, tmp_path: Path) -> None:  # type: ignore[no-untyped-def]
        reads = tmp_path / "reads.fastq"
        reads.write_text("@r1\nACGT\n+\nIIII\n")
        out_dir = tmp_path / "hifiasm_out"
        out_dir.mkdir()

        # Create mock GFA
        gfa_path = out_dir / "asm.bp.p_ctg.gfa"
        gfa_path.write_text("S\tctg1\tACGTACGTACGT\nL\tctg1\t+\tctg1\t+\t0M\n")

        result = assemble_locus_hifiasm(reads, out_dir, threads=4)

        cmd = mock_cmd.call_args[0][0]
        assert cmd[0] == "hifiasm"
        assert result.assembler == "hifiasm"
        assert result.num_contigs == 1


class TestGfaToFasta:
    def test_basic_conversion(self, tmp_path: Path) -> None:
        gfa = tmp_path / "test.gfa"
        gfa.write_text("H\tVN:Z:1.0\nS\tctg1\tACGTACGT\nS\tctg2\tGGCCTTAA\nL\tctg1\t+\tctg2\t+\t0M\n")

        fasta = tmp_path / "test.fasta"
        _gfa_to_fasta(gfa, fasta)

        records = list(read_fasta(fasta))
        assert len(records) == 2
        assert records[0] == ("ctg1", "ACGTACGT")
        assert records[1] == ("ctg2", "GGCCTTAA")
