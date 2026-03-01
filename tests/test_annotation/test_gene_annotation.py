"""Tests for general gene annotation via Liftoff."""

from __future__ import annotations

from pathlib import Path
from unittest.mock import patch

import polars as pl
import pytest

from immunopore.annotation.gene_annotation import (
    _parse_gff_attributes,
    parse_liftoff_gff,
    run_liftoff,
)


class TestParseGffAttributes:
    def test_basic_attributes(self) -> None:
        result = _parse_gff_attributes("ID=gene1;gene_name=IGHV1-2;gene_type=IG_V_gene")
        assert result["ID"] == "gene1"
        assert result["gene_name"] == "IGHV1-2"
        assert result["gene_type"] == "IG_V_gene"

    def test_empty_string(self) -> None:
        result = _parse_gff_attributes("")
        assert result == {}

    def test_no_equals(self) -> None:
        result = _parse_gff_attributes("something_without_equals")
        assert result == {}

    def test_value_with_equals(self) -> None:
        result = _parse_gff_attributes("key=val=ue")
        assert result["key"] == "val=ue"

    def test_mixed_items(self) -> None:
        result = _parse_gff_attributes("ID=gene1;notes;gene_name=IGHV1-2")
        assert result["ID"] == "gene1"
        assert result["gene_name"] == "IGHV1-2"
        assert "notes" not in result

    def test_whitespace_handling(self) -> None:
        result = _parse_gff_attributes("ID=gene1 ; gene_name=IGHV1-2")
        assert result["ID"] == "gene1"
        assert result["gene_name"] == "IGHV1-2"


class TestParseLiftoffGff:
    def test_basic_gff(self, tmp_path: Path) -> None:
        gff_content = (
            "##gff-version 3\n"
            "#comment line\n"
            "chr14\tliftoff\tgene\t100\t500\t.\t+\t.\tID=gene1;gene_name=IGHV1-2;gene_type=IG_V_gene\n"
            "chr14\tliftoff\texon\t100\t200\t0.95\t+\t0\tID=exon1;gene_name=IGHV1-2\n"
        )
        gff_path = tmp_path / "test.gff3"
        gff_path.write_text(gff_content)

        df = parse_liftoff_gff(gff_path)

        assert len(df) == 2
        assert df["seqid"][0] == "chr14"
        assert df["feature_type"][0] == "gene"
        assert df["start"][0] == 100
        assert df["end"][0] == 500
        assert df["gene_name"][0] == "IGHV1-2"
        assert df["gene_type"][0] == "IG_V_gene"
        assert df["strand"][0] == "+"
        # Score should be None for "."
        assert df["score"][0] is None
        # Phase should be None for "."
        assert df["phase"][0] is None

    def test_score_and_phase_parsing(self, tmp_path: Path) -> None:
        gff_content = (
            "chr14\tliftoff\texon\t100\t200\t0.95\t+\t0\tID=exon1;gene_name=IGHV1-2\n"
        )
        gff_path = tmp_path / "test.gff3"
        gff_path.write_text(gff_content)

        df = parse_liftoff_gff(gff_path)
        assert df["score"][0] == pytest.approx(0.95)
        assert df["phase"][0] == "0"

    def test_empty_file(self, tmp_path: Path) -> None:
        gff_path = tmp_path / "empty.gff3"
        gff_path.write_text("")

        df = parse_liftoff_gff(gff_path)
        assert df.is_empty()
        # Should still have correct schema
        assert "seqid" in df.columns
        assert "gene_name" in df.columns
        assert "gene_id" in df.columns

    def test_comments_only(self, tmp_path: Path) -> None:
        gff_path = tmp_path / "comments.gff3"
        gff_path.write_text("##gff-version 3\n# only comments\n")

        df = parse_liftoff_gff(gff_path)
        assert df.is_empty()

    def test_short_fields_skipped(self, tmp_path: Path) -> None:
        gff_content = (
            "chr14\tliftoff\tgene\t100\t500\t.\t+\t.\tID=gene1;gene_name=IGHV1-2\n"
            "short_line\n"  # Less than 9 fields
        )
        gff_path = tmp_path / "test.gff3"
        gff_path.write_text(gff_content)

        df = parse_liftoff_gff(gff_path)
        assert len(df) == 1

    def test_gene_id_from_id(self, tmp_path: Path) -> None:
        gff_content = (
            "chr14\tliftoff\tgene\t100\t500\t.\t+\t.\tID=my_gene_id;gene_name=IGHV1-2\n"
        )
        gff_path = tmp_path / "test.gff3"
        gff_path.write_text(gff_content)

        df = parse_liftoff_gff(gff_path)
        assert df["gene_id"][0] == "my_gene_id"

    def test_gene_id_from_gene_id_attr(self, tmp_path: Path) -> None:
        gff_content = (
            "chr14\tliftoff\tgene\t100\t500\t.\t+\t.\tID=id1;gene_id=ENSG123;gene_name=IGHV1-2\n"
        )
        gff_path = tmp_path / "test.gff3"
        gff_path.write_text(gff_content)

        df = parse_liftoff_gff(gff_path)
        assert df["gene_id"][0] == "ENSG123"

    def test_gene_type_from_biotype(self, tmp_path: Path) -> None:
        gff_content = (
            "chr14\tliftoff\tgene\t100\t500\t.\t+\t.\tID=id1;gene_name=TEST;biotype=protein_coding\n"
        )
        gff_path = tmp_path / "test.gff3"
        gff_path.write_text(gff_content)

        df = parse_liftoff_gff(gff_path)
        assert df["gene_type"][0] == "protein_coding"

    def test_multiple_genes(self, tmp_path: Path) -> None:
        gff_content = (
            "chr14\tliftoff\tgene\t100\t500\t.\t+\t.\tID=g1;gene_name=IGHV1-2\n"
            "chr14\tliftoff\tgene\t600\t900\t.\t-\t.\tID=g2;gene_name=IGHD2-1\n"
            "chr22\tliftoff\tgene\t1000\t2000\t.\t+\t.\tID=g3;gene_name=IGLV1-1\n"
        )
        gff_path = tmp_path / "test.gff3"
        gff_path.write_text(gff_content)

        df = parse_liftoff_gff(gff_path)
        assert len(df) == 3
        assert df["strand"][1] == "-"
        assert df["seqid"][2] == "chr22"


class TestRunLiftoff:
    @patch("immunopore.annotation.gene_annotation.run_command")
    def test_basic_call(self, mock_cmd, tmp_path: Path) -> None:  # type: ignore[no-untyped-def]
        assembly = tmp_path / "assembly.fasta"
        assembly.write_text(">ctg1\nACGT\n")
        reference = tmp_path / "ref.fasta"
        reference.write_text(">chr1\nACGT\n")
        gff = tmp_path / "ref.gff3"
        gff.write_text("")
        output = tmp_path / "output" / "liftoff.gff3"

        result = run_liftoff(assembly, reference, gff, output)

        assert result == output
        assert output.parent.exists()
        mock_cmd.assert_called_once()
        cmd = mock_cmd.call_args[0][0]
        assert cmd[0] == "liftoff"
        assert "-g" in cmd
        assert str(gff) in cmd
        assert "-o" in cmd
        assert str(output) in cmd
        assert str(assembly) in cmd
        assert str(reference) in cmd

    @patch("immunopore.annotation.gene_annotation.run_command")
    def test_custom_threads(self, mock_cmd, tmp_path: Path) -> None:  # type: ignore[no-untyped-def]
        assembly = tmp_path / "assembly.fasta"
        assembly.write_text(">ctg1\nACGT\n")
        reference = tmp_path / "ref.fasta"
        reference.write_text(">chr1\nACGT\n")
        gff = tmp_path / "ref.gff3"
        gff.write_text("")
        output = tmp_path / "liftoff.gff3"

        run_liftoff(assembly, reference, gff, output, threads=16)

        cmd = mock_cmd.call_args[0][0]
        assert "-p" in cmd
        p_idx = cmd.index("-p")
        assert cmd[p_idx + 1] == "16"

    @patch("immunopore.annotation.gene_annotation.run_command")
    def test_unmapped_file_path(self, mock_cmd, tmp_path: Path) -> None:  # type: ignore[no-untyped-def]
        assembly = tmp_path / "assembly.fasta"
        assembly.write_text(">ctg1\nACGT\n")
        reference = tmp_path / "ref.fasta"
        reference.write_text(">chr1\nACGT\n")
        gff = tmp_path / "ref.gff3"
        gff.write_text("")
        output = tmp_path / "outdir" / "liftoff.gff3"

        run_liftoff(assembly, reference, gff, output)

        cmd = mock_cmd.call_args[0][0]
        assert "-u" in cmd
        u_idx = cmd.index("-u")
        assert "unmapped.txt" in cmd[u_idx + 1]
