"""Tests for reference-guided scaffolding."""

from __future__ import annotations

from pathlib import Path
from unittest.mock import patch

import polars as pl

from immunopore.assembly.scaffolding import (
    _reverse_complement,
    order_contigs_from_paf,
    scaffold_contigs,
)
from immunopore.utils.io import read_fasta, write_fasta


class TestOrderContigsFromPaf:
    def test_basic_ordering(self) -> None:
        df = pl.DataFrame({
            "query_name": ["ctg2", "ctg1", "ctg3"],
            "query_length": [5000, 10000, 3000],
            "query_start": [0, 0, 0],
            "query_end": [5000, 10000, 3000],
            "strand": ["+", "+", "+"],
            "target_name": ["chr14", "chr14", "chr14"],
            "target_length": [107043718, 107043718, 107043718],
            "target_start": [200000, 100000, 300000],
            "target_end": [205000, 110000, 303000],
            "residue_matches": [4800, 9500, 2900],
            "alignment_block_length": [5000, 10000, 3000],
            "mapping_quality": [60, 60, 60],
        })

        ordered = order_contigs_from_paf(df)
        assert len(ordered) == 3
        # Should be sorted by target_start
        assert ordered[0]["name"] == "ctg1"
        assert ordered[1]["name"] == "ctg2"
        assert ordered[2]["name"] == "ctg3"

    def test_inversion_detection(self) -> None:
        df = pl.DataFrame({
            "query_name": ["ctg1"],
            "query_length": [5000],
            "query_start": [0],
            "query_end": [5000],
            "strand": ["-"],
            "target_name": ["chr14"],
            "target_length": [107043718],
            "target_start": [100000],
            "target_end": [105000],
            "residue_matches": [4800],
            "alignment_block_length": [5000],
            "mapping_quality": [60],
        })

        ordered = order_contigs_from_paf(df)
        assert ordered[0]["inverted"] is True

    def test_empty_paf(self) -> None:
        df = pl.DataFrame(schema={
            "query_name": pl.Utf8,
            "query_length": pl.Int64,
            "query_start": pl.Int64,
            "query_end": pl.Int64,
            "strand": pl.Utf8,
            "target_name": pl.Utf8,
            "target_length": pl.Int64,
            "target_start": pl.Int64,
            "target_end": pl.Int64,
            "residue_matches": pl.Int64,
            "alignment_block_length": pl.Int64,
            "mapping_quality": pl.Int64,
        })
        ordered = order_contigs_from_paf(df)
        assert ordered == []

    def test_multiple_alignments_per_contig(self) -> None:
        """Should take the alignment with highest mapping quality."""
        df = pl.DataFrame({
            "query_name": ["ctg1", "ctg1", "ctg2"],
            "query_length": [5000, 5000, 3000],
            "query_start": [0, 0, 0],
            "query_end": [5000, 5000, 3000],
            "strand": ["+", "-", "+"],
            "target_name": ["chr14", "chr14", "chr14"],
            "target_length": [107043718, 107043718, 107043718],
            "target_start": [100000, 500000, 200000],
            "target_end": [105000, 505000, 203000],
            "residue_matches": [4800, 3000, 2900],
            "alignment_block_length": [5000, 5000, 3000],
            "mapping_quality": [60, 10, 60],
        })

        ordered = order_contigs_from_paf(df)
        assert len(ordered) == 2
        # ctg1 should use the high-quality alignment at 100000
        assert ordered[0]["name"] == "ctg1"
        assert ordered[0]["target_start"] == 100000
        assert ordered[0]["inverted"] is False

    def test_strand_field(self) -> None:
        df = pl.DataFrame({
            "query_name": ["ctg1", "ctg2"],
            "query_length": [5000, 3000],
            "query_start": [0, 0],
            "query_end": [5000, 3000],
            "strand": ["+", "-"],
            "target_name": ["chr14", "chr14"],
            "target_length": [107043718, 107043718],
            "target_start": [100000, 200000],
            "target_end": [105000, 203000],
            "residue_matches": [4800, 2900],
            "alignment_block_length": [5000, 3000],
            "mapping_quality": [60, 60],
        })

        ordered = order_contigs_from_paf(df)
        assert ordered[0]["strand"] == "+"
        assert ordered[1]["strand"] == "-"
        assert ordered[0]["inverted"] is False
        assert ordered[1]["inverted"] is True


class TestReverseComplement:
    def test_basic(self) -> None:
        assert _reverse_complement("ACGT") == "ACGT"
        assert _reverse_complement("AAAA") == "TTTT"
        assert _reverse_complement("ACGN") == "NCGT"

    def test_lowercase(self) -> None:
        assert _reverse_complement("acgt") == "acgt"

    def test_empty_string(self) -> None:
        assert _reverse_complement("") == ""

    def test_single_base(self) -> None:
        assert _reverse_complement("A") == "T"
        assert _reverse_complement("C") == "G"

    def test_palindrome(self) -> None:
        # ACGT is its own reverse complement
        assert _reverse_complement("ACGT") == "ACGT"


class TestScaffoldContigs:
    @patch("immunopore.assembly.scaffolding.align_contigs_to_reference")
    @patch("immunopore.assembly.scaffolding.parse_paf")
    def test_basic_scaffolding(self, mock_parse_paf, mock_align, tmp_path: Path) -> None:  # type: ignore[no-untyped-def]
        # Create contigs
        contigs_path = tmp_path / "contigs.fasta"
        write_fasta([("ctg1", "AAAA"), ("ctg2", "CCCC")], contigs_path)

        ref = tmp_path / "ref.fasta"
        ref.write_text(">chr1\nACGT\n")
        output_fasta = tmp_path / "output" / "scaffold.fasta"

        # Mock PAF showing ctg1 at position 100, ctg2 at position 500
        mock_parse_paf.return_value = pl.DataFrame({
            "query_name": ["ctg1", "ctg2"],
            "query_length": [4, 4],
            "query_start": [0, 0],
            "query_end": [4, 4],
            "strand": ["+", "+"],
            "target_name": ["chr1", "chr1"],
            "target_length": [10000, 10000],
            "target_start": [100, 500],
            "target_end": [104, 504],
            "residue_matches": [4, 4],
            "alignment_block_length": [4, 4],
            "mapping_quality": [60, 60],
        })

        result = scaffold_contigs(contigs_path, ref, output_fasta)

        assert result == output_fasta
        assert output_fasta.exists()

        # Read the output and check scaffold
        scaffolds = dict(read_fasta(output_fasta))
        assert "scaffold_1" in scaffolds
        scaffold_seq = scaffolds["scaffold_1"]
        assert scaffold_seq.startswith("AAAA")
        assert scaffold_seq.endswith("CCCC")
        # Should have N gaps between
        assert "N" in scaffold_seq

    @patch("immunopore.assembly.scaffolding.align_contigs_to_reference")
    @patch("immunopore.assembly.scaffolding.parse_paf")
    def test_no_alignments(self, mock_parse_paf, mock_align, tmp_path: Path) -> None:  # type: ignore[no-untyped-def]
        contigs_path = tmp_path / "contigs.fasta"
        write_fasta([("ctg1", "AAAA"), ("ctg2", "CCCC")], contigs_path)

        ref = tmp_path / "ref.fasta"
        ref.write_text(">chr1\nACGT\n")
        output_fasta = tmp_path / "scaffold.fasta"

        mock_parse_paf.return_value = pl.DataFrame(schema={
            "query_name": pl.Utf8,
            "query_length": pl.Int64,
            "query_start": pl.Int64,
            "query_end": pl.Int64,
            "strand": pl.Utf8,
            "target_name": pl.Utf8,
            "target_length": pl.Int64,
            "target_start": pl.Int64,
            "target_end": pl.Int64,
            "residue_matches": pl.Int64,
            "alignment_block_length": pl.Int64,
            "mapping_quality": pl.Int64,
        })

        result = scaffold_contigs(contigs_path, ref, output_fasta)

        assert result == output_fasta
        scaffolds = dict(read_fasta(output_fasta))
        # All contigs written as-is
        assert "ctg1" in scaffolds
        assert "ctg2" in scaffolds

    @patch("immunopore.assembly.scaffolding.align_contigs_to_reference")
    @patch("immunopore.assembly.scaffolding.parse_paf")
    def test_inverted_contig(self, mock_parse_paf, mock_align, tmp_path: Path) -> None:  # type: ignore[no-untyped-def]
        contigs_path = tmp_path / "contigs.fasta"
        write_fasta([("ctg1", "AAAA")], contigs_path)

        ref = tmp_path / "ref.fasta"
        ref.write_text(">chr1\nACGT\n")
        output_fasta = tmp_path / "scaffold.fasta"

        mock_parse_paf.return_value = pl.DataFrame({
            "query_name": ["ctg1"],
            "query_length": [4],
            "query_start": [0],
            "query_end": [4],
            "strand": ["-"],
            "target_name": ["chr1"],
            "target_length": [10000],
            "target_start": [100],
            "target_end": [104],
            "residue_matches": [4],
            "alignment_block_length": [4],
            "mapping_quality": [60],
        })

        result = scaffold_contigs(contigs_path, ref, output_fasta)

        scaffolds = dict(read_fasta(output_fasta))
        assert "scaffold_1" in scaffolds
        # AAAA reverse complement = TTTT
        assert scaffolds["scaffold_1"] == "TTTT"

    @patch("immunopore.assembly.scaffolding.align_contigs_to_reference")
    @patch("immunopore.assembly.scaffolding.parse_paf")
    def test_unanchored_contigs(self, mock_parse_paf, mock_align, tmp_path: Path) -> None:  # type: ignore[no-untyped-def]
        contigs_path = tmp_path / "contigs.fasta"
        write_fasta([("ctg1", "AAAA"), ("ctg2", "CCCC"), ("ctg3", "GGGG")], contigs_path)

        ref = tmp_path / "ref.fasta"
        ref.write_text(">chr1\nACGT\n")
        output_fasta = tmp_path / "scaffold.fasta"

        # Only ctg1 aligns
        mock_parse_paf.return_value = pl.DataFrame({
            "query_name": ["ctg1"],
            "query_length": [4],
            "query_start": [0],
            "query_end": [4],
            "strand": ["+"],
            "target_name": ["chr1"],
            "target_length": [10000],
            "target_start": [100],
            "target_end": [104],
            "residue_matches": [4],
            "alignment_block_length": [4],
            "mapping_quality": [60],
        })

        result = scaffold_contigs(contigs_path, ref, output_fasta)

        scaffolds = dict(read_fasta(output_fasta))
        assert "scaffold_1" in scaffolds
        # Unanchored contigs should be prefixed with "unplaced_"
        assert "unplaced_ctg2" in scaffolds
        assert "unplaced_ctg3" in scaffolds

    @patch("immunopore.assembly.scaffolding.align_contigs_to_reference")
    @patch("immunopore.assembly.scaffolding.parse_paf")
    def test_gap_capping(self, mock_parse_paf, mock_align, tmp_path: Path) -> None:  # type: ignore[no-untyped-def]
        contigs_path = tmp_path / "contigs.fasta"
        write_fasta([("ctg1", "AAAA"), ("ctg2", "CCCC")], contigs_path)

        ref = tmp_path / "ref.fasta"
        ref.write_text(">chr1\nACGT\n")
        output_fasta = tmp_path / "scaffold.fasta"

        # Gap between ctg1 and ctg2 is huge (50000 bp)
        mock_parse_paf.return_value = pl.DataFrame({
            "query_name": ["ctg1", "ctg2"],
            "query_length": [4, 4],
            "query_start": [0, 0],
            "query_end": [4, 4],
            "strand": ["+", "+"],
            "target_name": ["chr1", "chr1"],
            "target_length": [100000, 100000],
            "target_start": [100, 50100],
            "target_end": [104, 50104],
            "residue_matches": [4, 4],
            "alignment_block_length": [4, 4],
            "mapping_quality": [60, 60],
        })

        result = scaffold_contigs(contigs_path, ref, output_fasta, gap_size=100)

        scaffolds = dict(read_fasta(output_fasta))
        scaffold_seq = scaffolds["scaffold_1"]
        # Gap should be capped at 10000
        n_count = scaffold_seq.count("N")
        assert n_count <= 10000

    @patch("immunopore.assembly.scaffolding.align_contigs_to_reference")
    @patch("immunopore.assembly.scaffolding.parse_paf")
    def test_minimum_gap_size(self, mock_parse_paf, mock_align, tmp_path: Path) -> None:  # type: ignore[no-untyped-def]
        contigs_path = tmp_path / "contigs.fasta"
        write_fasta([("ctg1", "AAAA"), ("ctg2", "CCCC")], contigs_path)

        ref = tmp_path / "ref.fasta"
        ref.write_text(">chr1\nACGT\n")
        output_fasta = tmp_path / "scaffold.fasta"

        # Overlapping regions (gap would be negative)
        mock_parse_paf.return_value = pl.DataFrame({
            "query_name": ["ctg1", "ctg2"],
            "query_length": [4, 4],
            "query_start": [0, 0],
            "query_end": [4, 4],
            "strand": ["+", "+"],
            "target_name": ["chr1", "chr1"],
            "target_length": [10000, 10000],
            "target_start": [100, 102],  # Overlapping
            "target_end": [104, 106],
            "residue_matches": [4, 4],
            "alignment_block_length": [4, 4],
            "mapping_quality": [60, 60],
        })

        result = scaffold_contigs(contigs_path, ref, output_fasta, gap_size=50)

        scaffolds = dict(read_fasta(output_fasta))
        scaffold_seq = scaffolds["scaffold_1"]
        # Gap should use minimum gap_size
        n_count = scaffold_seq.count("N")
        assert n_count >= 50
