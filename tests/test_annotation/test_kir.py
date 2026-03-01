"""Tests for KIR haplotype annotation."""

from __future__ import annotations

from pathlib import Path
from unittest.mock import patch

import polars as pl
import pytest

from immunopore.annotation.kir import (
    KIR_FRAMEWORK,
    KIR_GENES,
    KIR_HAPLOTYPE_A_MARKERS,
    KIR_HAPLOTYPE_B_MARKERS,
    annotate_kir,
    classify_kir_haplotype,
    identify_present_kir_genes,
)
from immunopore.models import KIRHaplotypeResult
from immunopore.utils.io import write_fasta


class TestClassifyKIRHaplotype:
    def test_haplotype_a(self) -> None:
        genes = ["KIR3DL3", "KIR2DL1", "KIR2DL3", "KIR3DL1", "KIR2DS4", "KIR3DL2"]
        assert classify_kir_haplotype(genes) == "A"

    def test_haplotype_b(self) -> None:
        genes = ["KIR3DL3", "KIR2DL2", "KIR2DL5A", "KIR2DS1", "KIR2DS2", "KIR3DS1", "KIR3DL2"]
        assert classify_kir_haplotype(genes) == "B"

    def test_empty_unknown(self) -> None:
        assert classify_kir_haplotype([]) == "unknown"

    def test_framework_only(self) -> None:
        genes = ["KIR3DL3", "KIR3DP1", "KIR2DL4", "KIR3DL2"]
        assert classify_kir_haplotype(genes) == "unknown"

    def test_mixed_favoring_b(self) -> None:
        # More B markers than A markers -> B
        genes = ["KIR2DL1", "KIR2DL2", "KIR2DL5A", "KIR2DS1", "KIR2DS2"]
        assert classify_kir_haplotype(genes) == "B"

    def test_equal_markers(self) -> None:
        # Equal markers: a_markers > 0, so A
        genes = ["KIR2DL1", "KIR2DL2"]
        assert classify_kir_haplotype(genes) == "A"

    def test_single_a_marker(self) -> None:
        genes = ["KIR2DL1"]
        assert classify_kir_haplotype(genes) == "A"

    def test_single_b_marker(self) -> None:
        genes = ["KIR2DL2"]
        assert classify_kir_haplotype(genes) == "B"


class TestKIRGenes:
    def test_gene_list(self) -> None:
        assert "KIR2DL1" in KIR_GENES
        assert "KIR3DL1" in KIR_GENES
        assert len(KIR_GENES) >= 15

    def test_framework_genes(self) -> None:
        for gene in KIR_FRAMEWORK:
            assert gene in KIR_GENES

    def test_marker_genes_in_gene_list(self) -> None:
        for gene in KIR_HAPLOTYPE_A_MARKERS:
            assert gene in KIR_GENES
        for gene in KIR_HAPLOTYPE_B_MARKERS:
            assert gene in KIR_GENES

    def test_no_overlap_a_b_markers(self) -> None:
        assert KIR_HAPLOTYPE_A_MARKERS & KIR_HAPLOTYPE_B_MARKERS == set()


class TestIdentifyPresentKIRGenes:
    @patch("immunopore.annotation.kir.run_command")
    @patch("immunopore.annotation.kir.parse_paf")
    def test_genes_found(self, mock_parse_paf, mock_cmd, tmp_path: Path) -> None:  # type: ignore[no-untyped-def]
        assembly = tmp_path / "assembly.fasta"
        assembly.write_text(">ctg1\nACGT\n")
        kir_db = tmp_path / "kir_db.fasta"
        kir_db.write_text(">KIR2DL1*001\nACGT\n")

        mock_parse_paf.return_value = pl.DataFrame({
            "query_name": ["KIR2DL1*001", "KIR3DL1*002", "KIR2DS4*001"],
            "query_length": [1000, 1000, 1000],
            "query_start": [0, 0, 0],
            "query_end": [950, 900, 800],
            "strand": ["+", "+", "+"],
            "target_name": ["ctg1", "ctg1", "ctg1"],
            "target_length": [10000, 10000, 10000],
            "target_start": [100, 2000, 5000],
            "target_end": [1100, 3000, 6000],
            "residue_matches": [940, 890, 780],
            "alignment_block_length": [950, 900, 800],
            "mapping_quality": [60, 60, 60],
        })

        genes = identify_present_kir_genes(assembly, kir_db)

        assert "KIR2DL1" in genes
        assert "KIR3DL1" in genes
        assert "KIR2DS4" in genes

    @patch("immunopore.annotation.kir.run_command")
    @patch("immunopore.annotation.kir.parse_paf")
    def test_empty_paf(self, mock_parse_paf, mock_cmd, tmp_path: Path) -> None:  # type: ignore[no-untyped-def]
        assembly = tmp_path / "assembly.fasta"
        assembly.write_text(">ctg1\nACGT\n")
        kir_db = tmp_path / "kir_db.fasta"
        kir_db.write_text(">KIR2DL1\nACGT\n")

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

        genes = identify_present_kir_genes(assembly, kir_db)
        assert genes == []

    @patch("immunopore.annotation.kir.run_command")
    @patch("immunopore.annotation.kir.parse_paf")
    def test_low_identity_filtered(self, mock_parse_paf, mock_cmd, tmp_path: Path) -> None:  # type: ignore[no-untyped-def]
        assembly = tmp_path / "assembly.fasta"
        assembly.write_text(">ctg1\nACGT\n")
        kir_db = tmp_path / "kir_db.fasta"
        kir_db.write_text(">KIR2DL1\nACGT\n")

        mock_parse_paf.return_value = pl.DataFrame({
            "query_name": ["KIR2DL1*001"],
            "query_length": [1000],
            "query_start": [0],
            "query_end": [900],
            "strand": ["+"],
            "target_name": ["ctg1"],
            "target_length": [10000],
            "target_start": [100],
            "target_end": [1000],
            "residue_matches": [500],  # Low identity: 500/900 = 55%
            "alignment_block_length": [900],
            "mapping_quality": [60],
        })

        genes = identify_present_kir_genes(assembly, kir_db, min_identity=0.90)
        assert genes == []

    @patch("immunopore.annotation.kir.run_command")
    @patch("immunopore.annotation.kir.parse_paf")
    def test_low_coverage_filtered(self, mock_parse_paf, mock_cmd, tmp_path: Path) -> None:  # type: ignore[no-untyped-def]
        assembly = tmp_path / "assembly.fasta"
        assembly.write_text(">ctg1\nACGT\n")
        kir_db = tmp_path / "kir_db.fasta"
        kir_db.write_text(">KIR2DL1\nACGT\n")

        mock_parse_paf.return_value = pl.DataFrame({
            "query_name": ["KIR2DL1*001"],
            "query_length": [1000],
            "query_start": [0],
            "query_end": [100],  # Low coverage: 100/1000 = 10%
            "strand": ["+"],
            "target_name": ["ctg1"],
            "target_length": [10000],
            "target_start": [100],
            "target_end": [200],
            "residue_matches": [98],
            "alignment_block_length": [100],
            "mapping_quality": [60],
        })

        genes = identify_present_kir_genes(assembly, kir_db, min_coverage=0.50)
        assert genes == []

    @patch("immunopore.annotation.kir.run_command")
    @patch("immunopore.annotation.kir.parse_paf")
    def test_results_sorted(self, mock_parse_paf, mock_cmd, tmp_path: Path) -> None:  # type: ignore[no-untyped-def]
        assembly = tmp_path / "assembly.fasta"
        assembly.write_text(">ctg1\nACGT\n")
        kir_db = tmp_path / "kir_db.fasta"
        kir_db.write_text(">KIR3DL1\nACGT\n")

        mock_parse_paf.return_value = pl.DataFrame({
            "query_name": ["KIR3DL1*001", "KIR2DL1*001"],
            "query_length": [1000, 1000],
            "query_start": [0, 0],
            "query_end": [950, 950],
            "strand": ["+", "+"],
            "target_name": ["ctg1", "ctg1"],
            "target_length": [10000, 10000],
            "target_start": [100, 2000],
            "target_end": [1100, 3000],
            "residue_matches": [940, 940],
            "alignment_block_length": [950, 950],
            "mapping_quality": [60, 60],
        })

        genes = identify_present_kir_genes(assembly, kir_db)
        assert genes == sorted(genes)


class TestAnnotateKIR:
    @patch("immunopore.annotation.kir.identify_present_kir_genes")
    def test_both_haplotypes(self, mock_identify, tmp_path: Path) -> None:  # type: ignore[no-untyped-def]
        hp1 = tmp_path / "hp1.fasta"
        hp1.write_text(">ctg1\nACGT\n")
        hp2 = tmp_path / "hp2.fasta"
        hp2.write_text(">ctg2\nACGT\n")
        kir_db = tmp_path / "kir_db.fasta"
        kir_db.write_text(">KIR\nACGT\n")

        mock_identify.side_effect = [
            ["KIR2DL1", "KIR2DL3", "KIR3DL1", "KIR2DS4"],  # Haplotype A
            ["KIR2DL2", "KIR2DL5A", "KIR2DS1", "KIR2DS2"],  # Haplotype B
        ]

        results = annotate_kir(hp1, hp2, kir_db)

        assert len(results) == 2
        assert results[0].framework == "A"
        assert results[1].framework == "B"

    @patch("immunopore.annotation.kir.identify_present_kir_genes")
    def test_single_haplotype(self, mock_identify, tmp_path: Path) -> None:  # type: ignore[no-untyped-def]
        hp1 = tmp_path / "hp1.fasta"
        hp1.write_text(">ctg1\nACGT\n")
        kir_db = tmp_path / "kir_db.fasta"
        kir_db.write_text(">KIR\nACGT\n")

        mock_identify.return_value = ["KIR2DL1", "KIR3DL1"]

        results = annotate_kir(hp1, None, kir_db)

        assert len(results) == 1

    def test_both_none(self, tmp_path: Path) -> None:
        kir_db = tmp_path / "kir_db.fasta"
        kir_db.write_text(">KIR\nACGT\n")

        results = annotate_kir(None, None, kir_db)
        assert results == []

    def test_nonexistent_assembly(self, tmp_path: Path) -> None:
        kir_db = tmp_path / "kir_db.fasta"
        kir_db.write_text(">KIR\nACGT\n")

        results = annotate_kir(tmp_path / "nonexistent.fasta", None, kir_db)
        assert results == []

    @patch("immunopore.annotation.kir.identify_present_kir_genes")
    def test_result_type(self, mock_identify, tmp_path: Path) -> None:  # type: ignore[no-untyped-def]
        hp1 = tmp_path / "hp1.fasta"
        hp1.write_text(">ctg1\nACGT\n")
        kir_db = tmp_path / "kir_db.fasta"
        kir_db.write_text(">KIR\nACGT\n")

        mock_identify.return_value = ["KIR2DL1"]

        results = annotate_kir(hp1, None, kir_db)

        assert isinstance(results[0], KIRHaplotypeResult)
        assert results[0].present_genes == ["KIR2DL1"]
