"""Tests for HLA typing."""

from __future__ import annotations

from pathlib import Path
from unittest.mock import MagicMock, patch

import polars as pl
import pytest

from immunopore.annotation.hla import (
    HLA_GENES,
    extract_hla_gene_sequences,
    type_all_hla,
    type_hla_gene,
)
from immunopore.models import HLATypingResult
from immunopore.utils.io import write_fasta


class TestHLAGenes:
    def test_gene_list(self) -> None:
        assert "HLA-A" in HLA_GENES
        assert "HLA-B" in HLA_GENES
        assert "HLA-DRB1" in HLA_GENES
        assert len(HLA_GENES) >= 10

    def test_class_i_genes(self) -> None:
        assert "HLA-A" in HLA_GENES
        assert "HLA-B" in HLA_GENES
        assert "HLA-C" in HLA_GENES

    def test_class_ii_genes(self) -> None:
        assert "HLA-DRB1" in HLA_GENES
        assert "HLA-DQA1" in HLA_GENES
        assert "HLA-DQB1" in HLA_GENES
        assert "HLA-DPA1" in HLA_GENES
        assert "HLA-DPB1" in HLA_GENES


class TestExtractHLAGeneSequences:
    def test_basic_extraction(self, tmp_path: Path) -> None:
        # Create assembly FASTA
        seq = "ACGT" * 250  # 1000 bases
        assembly = tmp_path / "assembly.fasta"
        write_fasta([("ctg1", seq)], assembly)

        # Create GFF3 with HLA-A gene
        gff_path = tmp_path / "liftoff.gff3"
        gff_content = (
            "ctg1\tliftoff\tgene\t1\t100\t.\t+\t.\tgene_name=HLA-A;ID=hla_a\n"
        )
        gff_path.write_text(gff_content)

        output_dir = tmp_path / "output"
        result = extract_hla_gene_sequences(assembly, gff_path, output_dir)

        assert "HLA-A" in result
        assert result["HLA-A"].exists()

    def test_minus_strand_extraction(self, tmp_path: Path) -> None:
        seq = "ACGT" * 250
        assembly = tmp_path / "assembly.fasta"
        write_fasta([("ctg1", seq)], assembly)

        gff_path = tmp_path / "liftoff.gff3"
        gff_content = (
            "ctg1\tliftoff\tgene\t1\t100\t.\t-\t.\tgene_name=HLA-B;ID=hla_b\n"
        )
        gff_path.write_text(gff_content)

        output_dir = tmp_path / "output"
        result = extract_hla_gene_sequences(assembly, gff_path, output_dir)

        assert "HLA-B" in result

    def test_multiple_genes(self, tmp_path: Path) -> None:
        seq = "ACGT" * 500
        assembly = tmp_path / "assembly.fasta"
        write_fasta([("ctg1", seq)], assembly)

        gff_path = tmp_path / "liftoff.gff3"
        gff_content = (
            "ctg1\tliftoff\tgene\t1\t100\t.\t+\t.\tgene_name=HLA-A;ID=hla_a\n"
            "ctg1\tliftoff\tgene\t200\t400\t.\t+\t.\tgene_name=HLA-B;ID=hla_b\n"
        )
        gff_path.write_text(gff_content)

        output_dir = tmp_path / "output"
        result = extract_hla_gene_sequences(assembly, gff_path, output_dir)

        assert "HLA-A" in result
        assert "HLA-B" in result

    def test_custom_gene_list(self, tmp_path: Path) -> None:
        seq = "ACGT" * 250
        assembly = tmp_path / "assembly.fasta"
        write_fasta([("ctg1", seq)], assembly)

        gff_path = tmp_path / "liftoff.gff3"
        gff_content = (
            "ctg1\tliftoff\tgene\t1\t100\t.\t+\t.\tgene_name=HLA-A;ID=hla_a\n"
            "ctg1\tliftoff\tgene\t200\t400\t.\t+\t.\tgene_name=HLA-B;ID=hla_b\n"
        )
        gff_path.write_text(gff_content)

        output_dir = tmp_path / "output"
        result = extract_hla_gene_sequences(
            assembly, gff_path, output_dir, genes=["HLA-A"]
        )

        assert "HLA-A" in result
        assert "HLA-B" not in result

    def test_no_matching_genes(self, tmp_path: Path) -> None:
        seq = "ACGT" * 250
        assembly = tmp_path / "assembly.fasta"
        write_fasta([("ctg1", seq)], assembly)

        gff_path = tmp_path / "liftoff.gff3"
        gff_content = (
            "ctg1\tliftoff\tgene\t1\t100\t.\t+\t.\tgene_name=SOME_OTHER_GENE;ID=x\n"
        )
        gff_path.write_text(gff_content)

        output_dir = tmp_path / "output"
        result = extract_hla_gene_sequences(assembly, gff_path, output_dir)

        assert result == {}

    def test_missing_seqid_in_assembly(self, tmp_path: Path) -> None:
        seq = "ACGT" * 250
        assembly = tmp_path / "assembly.fasta"
        write_fasta([("ctg1", seq)], assembly)

        gff_path = tmp_path / "liftoff.gff3"
        gff_content = (
            "nonexistent_ctg\tliftoff\tgene\t1\t100\t.\t+\t.\tgene_name=HLA-A;ID=hla_a\n"
        )
        gff_path.write_text(gff_content)

        output_dir = tmp_path / "output"
        result = extract_hla_gene_sequences(assembly, gff_path, output_dir)

        assert result == {}

    def test_skips_non_gene_features(self, tmp_path: Path) -> None:
        seq = "ACGT" * 250
        assembly = tmp_path / "assembly.fasta"
        write_fasta([("ctg1", seq)], assembly)

        gff_path = tmp_path / "liftoff.gff3"
        gff_content = (
            "# comment\n"
            "ctg1\tliftoff\texon\t1\t100\t.\t+\t.\tgene_name=HLA-A;ID=exon1\n"
            "ctg1\tliftoff\tgene\t1\t100\t.\t+\t.\tgene_name=HLA-A;ID=gene1\n"
        )
        gff_path.write_text(gff_content)

        output_dir = tmp_path / "output"
        result = extract_hla_gene_sequences(assembly, gff_path, output_dir)

        # Should only pick up the gene feature
        assert "HLA-A" in result

    def test_name_attr_fallback(self, tmp_path: Path) -> None:
        seq = "ACGT" * 250
        assembly = tmp_path / "assembly.fasta"
        write_fasta([("ctg1", seq)], assembly)

        gff_path = tmp_path / "liftoff.gff3"
        gff_content = (
            "ctg1\tliftoff\tgene\t1\t100\t.\t+\t.\tName=HLA-A;ID=gene1\n"
        )
        gff_path.write_text(gff_content)

        output_dir = tmp_path / "output"
        result = extract_hla_gene_sequences(assembly, gff_path, output_dir)

        assert "HLA-A" in result


class TestTypeHLAGene:
    @patch("immunopore.annotation.hla.run_command")
    @patch("immunopore.utils.io.parse_paf")
    def test_successful_typing(self, mock_parse_paf, mock_cmd, tmp_path: Path) -> None:  # type: ignore[no-untyped-def]
        gene_fasta = tmp_path / "HLA-A.fasta"
        gene_fasta.write_text(">HLA-A_ctg1:1-100\nACGT\n")
        hla_db = tmp_path / "hla_db.fasta"
        hla_db.write_text(">HLA-A*01:01\nACGT\n")

        mock_parse_paf.return_value = pl.DataFrame({
            "query_name": ["HLA-A_ctg1:1-100", "HLA-A_ctg1:1-100"],
            "query_length": [100, 100],
            "query_start": [0, 0],
            "query_end": [100, 100],
            "strand": ["+", "+"],
            "target_name": ["HLA-A*01:01:01:01", "HLA-A*02:01:01:01"],
            "target_length": [3000, 3000],
            "target_start": [0, 0],
            "target_end": [100, 100],
            "residue_matches": [98, 95],
            "alignment_block_length": [100, 100],
            "mapping_quality": [60, 60],
        })

        result = type_hla_gene(gene_fasta, hla_db, "HLA-A")

        assert isinstance(result, HLATypingResult)
        assert result.gene == "HLA-A"
        assert result.allele1 == "HLA-A*01:01:01:01"
        assert result.allele2 == "HLA-A*02:01:01:01"
        assert result.confidence == pytest.approx(0.98)
        assert result.resolution_fields == 4  # 3 colons + 1

    @patch("immunopore.annotation.hla.run_command")
    @patch("immunopore.utils.io.parse_paf")
    def test_empty_paf(self, mock_parse_paf, mock_cmd, tmp_path: Path) -> None:  # type: ignore[no-untyped-def]
        gene_fasta = tmp_path / "HLA-A.fasta"
        gene_fasta.write_text(">HLA-A\nACGT\n")
        hla_db = tmp_path / "hla_db.fasta"
        hla_db.write_text(">HLA-A*01:01\nACGT\n")

        mock_parse_paf.return_value = pl.DataFrame(
            schema={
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
            }
        )

        result = type_hla_gene(gene_fasta, hla_db, "HLA-A")

        assert result.gene == "HLA-A"
        assert result.allele1 == "unresolved"
        assert result.confidence == 0.0

    @patch("immunopore.annotation.hla.run_command")
    @patch("immunopore.utils.io.parse_paf")
    def test_single_allele(self, mock_parse_paf, mock_cmd, tmp_path: Path) -> None:  # type: ignore[no-untyped-def]
        gene_fasta = tmp_path / "HLA-A.fasta"
        gene_fasta.write_text(">HLA-A\nACGT\n")
        hla_db = tmp_path / "hla_db.fasta"
        hla_db.write_text(">HLA-A*01:01\nACGT\n")

        mock_parse_paf.return_value = pl.DataFrame({
            "query_name": ["HLA-A_ctg1"],
            "query_length": [100],
            "query_start": [0],
            "query_end": [100],
            "strand": ["+"],
            "target_name": ["HLA-A*01:01"],
            "target_length": [3000],
            "target_start": [0],
            "target_end": [100],
            "residue_matches": [99],
            "alignment_block_length": [100],
            "mapping_quality": [60],
        })

        result = type_hla_gene(gene_fasta, hla_db, "HLA-A")

        assert result.allele1 == "HLA-A*01:01"
        assert result.allele2 is None
        assert result.resolution_fields == 2

    @patch("immunopore.annotation.hla.run_command")
    @patch("immunopore.utils.io.parse_paf")
    def test_no_colon_in_allele(self, mock_parse_paf, mock_cmd, tmp_path: Path) -> None:  # type: ignore[no-untyped-def]
        gene_fasta = tmp_path / "HLA-A.fasta"
        gene_fasta.write_text(">HLA-A\nACGT\n")
        hla_db = tmp_path / "hla_db.fasta"
        hla_db.write_text(">HLA-A\nACGT\n")

        mock_parse_paf.return_value = pl.DataFrame({
            "query_name": ["q1"],
            "query_length": [100],
            "query_start": [0],
            "query_end": [100],
            "strand": ["+"],
            "target_name": ["simpleallele"],
            "target_length": [100],
            "target_start": [0],
            "target_end": [100],
            "residue_matches": [100],
            "alignment_block_length": [100],
            "mapping_quality": [60],
        })

        result = type_hla_gene(gene_fasta, hla_db, "HLA-A")
        assert result.resolution_fields == 1


class TestTypeAllHLA:
    @patch("immunopore.annotation.hla.type_hla_gene")
    @patch("immunopore.annotation.hla.extract_hla_gene_sequences")
    def test_type_all(self, mock_extract, mock_type, tmp_path: Path) -> None:  # type: ignore[no-untyped-def]
        assembly = tmp_path / "assembly.fasta"
        assembly.write_text(">ctg1\nACGT\n")
        gff_path = tmp_path / "liftoff.gff3"
        gff_path.write_text("")
        hla_db = tmp_path / "hla_db.fasta"
        hla_db.write_text(">HLA-A*01:01\nACGT\n")

        gene_fasta_a = tmp_path / "HLA-A.fasta"
        gene_fasta_a.write_text(">HLA-A\nACGT\n")
        gene_fasta_b = tmp_path / "HLA-B.fasta"
        gene_fasta_b.write_text(">HLA-B\nACGT\n")

        mock_extract.return_value = {
            "HLA-A": gene_fasta_a,
            "HLA-B": gene_fasta_b,
        }

        mock_type.return_value = HLATypingResult(
            gene="HLA-A", allele1="HLA-A*01:01", confidence=0.99
        )

        results = type_all_hla(
            assembly, gff_path, hla_db, tmp_path / "output"
        )

        assert "HLA-A" in results
        assert "HLA-B" in results
        assert mock_type.call_count == 2

    @patch("immunopore.annotation.hla.type_hla_gene")
    @patch("immunopore.annotation.hla.extract_hla_gene_sequences")
    def test_no_genes_extracted(self, mock_extract, mock_type, tmp_path: Path) -> None:  # type: ignore[no-untyped-def]
        assembly = tmp_path / "assembly.fasta"
        assembly.write_text(">ctg1\nACGT\n")
        gff_path = tmp_path / "liftoff.gff3"
        gff_path.write_text("")
        hla_db = tmp_path / "hla_db.fasta"
        hla_db.write_text("")

        mock_extract.return_value = {}

        results = type_all_hla(assembly, gff_path, hla_db, tmp_path / "output")

        assert results == {}
        mock_type.assert_not_called()
