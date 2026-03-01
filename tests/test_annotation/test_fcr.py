"""Tests for Fc receptor annotation."""

from __future__ import annotations

from pathlib import Path
from typing import Any

import polars as pl
import pytest

from immunopore.annotation.fcr import (
    FCAR_GENES,
    FCER_GENES,
    FCGR_GENES,
    FCR_KNOWN_VARIANTS,
    annotate_fcr,
)
from immunopore.utils.io import write_fasta


class TestFCRConstants:
    def test_fcgr_genes(self) -> None:
        assert "FCGR1A" in FCGR_GENES
        assert "FCGR2A" in FCGR_GENES
        assert "FCGR3A" in FCGR_GENES
        assert "FCGR3B" in FCGR_GENES
        assert len(FCGR_GENES) == 7

    def test_fcar_genes(self) -> None:
        assert "FCAR" in FCAR_GENES
        assert len(FCAR_GENES) == 1

    def test_fcer_genes(self) -> None:
        assert "FCER1A" in FCER_GENES
        assert "FCER1G" in FCER_GENES
        assert len(FCER_GENES) == 2

    def test_known_variants_fcgr2a(self) -> None:
        assert "FCGR2A" in FCR_KNOWN_VARIANTS
        variant = FCR_KNOWN_VARIANTS["FCGR2A"][0]
        assert variant["name"] == "H131R"
        assert variant["codon_ref"] == "CAT"
        assert variant["codon_alt"] == "CGT"

    def test_known_variants_fcgr3a(self) -> None:
        assert "FCGR3A" in FCR_KNOWN_VARIANTS
        variant = FCR_KNOWN_VARIANTS["FCGR3A"][0]
        assert variant["name"] == "V158F"
        assert variant["codon_ref"] == "GTT"
        assert variant["codon_alt"] == "TTT"


class TestAnnotateFCR:
    def _make_gff(self, tmp_path: Path, genes: list[dict[str, str | int]]) -> Path:
        """Helper to create a GFF3 file with gene entries."""
        gff_path = tmp_path / "liftoff.gff3"
        lines = ["##gff-version 3\n"]
        for g in genes:
            attrs = f"ID={g['name']};gene_name={g['name']}"
            line = (
                f"{g['seqid']}\tliftoff\t{g.get('feature_type', 'gene')}\t"
                f"{g['start']}\t{g['end']}\t.\t+\t.\t{attrs}\n"
            )
            lines.append(line)
        gff_path.write_text("".join(lines))
        return gff_path

    def test_empty_gff(self, tmp_path: Path) -> None:
        assembly = tmp_path / "assembly.fasta"
        write_fasta([("ctg1", "ACGT" * 100)], assembly)
        gff_path = tmp_path / "empty.gff3"
        gff_path.write_text("##gff-version 3\n")
        out_dir = tmp_path / "output"

        result = annotate_fcr(assembly, gff_path, out_dir)

        assert result["genes_found"] == []
        assert result["variant_calls"] == {}
        assert result["copy_numbers"] == {}
        assert out_dir.exists()

    def test_genes_found(self, tmp_path: Path) -> None:
        # Create assembly with a sequence
        seq = "ACGT" * 250  # 1000 bases
        assembly = tmp_path / "assembly.fasta"
        write_fasta([("ctg1", seq)], assembly)

        gff_path = self._make_gff(tmp_path, [
            {"name": "FCGR2A", "seqid": "ctg1", "start": 1, "end": 100},
            {"name": "FCGR3A", "seqid": "ctg1", "start": 200, "end": 400},
        ])
        out_dir = tmp_path / "output"

        result = annotate_fcr(assembly, gff_path, out_dir)

        assert "FCGR2A" in result["genes_found"]
        assert "FCGR3A" in result["genes_found"]

    def test_copy_numbers(self, tmp_path: Path) -> None:
        seq = "ACGT" * 250
        assembly = tmp_path / "assembly.fasta"
        write_fasta([("ctg1", seq)], assembly)

        # Two copies of FCGR3B
        gff_path = self._make_gff(tmp_path, [
            {"name": "FCGR3B", "seqid": "ctg1", "start": 1, "end": 100},
            {"name": "FCGR3B", "seqid": "ctg1", "start": 200, "end": 300},
        ])
        out_dir = tmp_path / "output"

        result = annotate_fcr(assembly, gff_path, out_dir)

        assert result["copy_numbers"]["FCGR3B"] == 2

    def test_variant_call_alt(self, tmp_path: Path) -> None:
        # Build a sequence containing the alt codon for FCGR3A V158F: "TTT"
        seq = "ACGT" * 10 + "TTT" + "ACGT" * 50
        assembly = tmp_path / "assembly.fasta"
        write_fasta([("ctg1", seq)], assembly)

        gff_path = self._make_gff(tmp_path, [
            {"name": "FCGR3A", "seqid": "ctg1", "start": 1, "end": len(seq)},
        ])
        out_dir = tmp_path / "output"

        result = annotate_fcr(assembly, gff_path, out_dir)

        assert "FCGR3A" in result["variant_calls"]
        calls = result["variant_calls"]["FCGR3A"]
        assert any(c["variant"] == "V158F" and c["genotype"] == "F" for c in calls)

    def test_variant_call_ref(self, tmp_path: Path) -> None:
        # Build a sequence containing the ref codon for FCGR3A V158F: "GTT" but not "TTT"
        seq = "AAAA" * 10 + "GTT" + "AAAA" * 50
        assembly = tmp_path / "assembly.fasta"
        write_fasta([("ctg1", seq)], assembly)

        gff_path = self._make_gff(tmp_path, [
            {"name": "FCGR3A", "seqid": "ctg1", "start": 1, "end": len(seq)},
        ])
        out_dir = tmp_path / "output"

        result = annotate_fcr(assembly, gff_path, out_dir)

        assert "FCGR3A" in result["variant_calls"]
        calls = result["variant_calls"]["FCGR3A"]
        assert any(c["variant"] == "V158F" and c["genotype"] == "V" for c in calls)

    def test_variant_missing_seqid(self, tmp_path: Path) -> None:
        # GFF references a seqid not in assembly
        seq = "ACGT" * 100
        assembly = tmp_path / "assembly.fasta"
        write_fasta([("ctg1", seq)], assembly)

        gff_path = self._make_gff(tmp_path, [
            {"name": "FCGR2A", "seqid": "nonexistent", "start": 1, "end": 100},
        ])
        out_dir = tmp_path / "output"

        result = annotate_fcr(assembly, gff_path, out_dir)
        # Should not crash, just no variant calls
        assert "FCGR2A" not in result["variant_calls"]

    def test_no_variant_when_gene_absent(self, tmp_path: Path) -> None:
        seq = "ACGT" * 100
        assembly = tmp_path / "assembly.fasta"
        write_fasta([("ctg1", seq)], assembly)

        # Only FCAR, which has no known variants
        gff_path = self._make_gff(tmp_path, [
            {"name": "FCAR", "seqid": "ctg1", "start": 1, "end": 100},
        ])
        out_dir = tmp_path / "output"

        result = annotate_fcr(assembly, gff_path, out_dir)

        assert result["variant_calls"] == {}

    def test_non_gene_features_filtered(self, tmp_path: Path) -> None:
        """Ensure only gene feature types are counted, not exon/CDS."""
        seq = "ACGT" * 100
        assembly = tmp_path / "assembly.fasta"
        write_fasta([("ctg1", seq)], assembly)

        gff_path = self._make_gff(tmp_path, [
            {"name": "FCGR2A", "seqid": "ctg1", "start": 1, "end": 100, "feature_type": "gene"},
            {"name": "FCGR2A", "seqid": "ctg1", "start": 1, "end": 50, "feature_type": "exon"},
        ])
        out_dir = tmp_path / "output"

        result = annotate_fcr(assembly, gff_path, out_dir)

        assert result["copy_numbers"]["FCGR2A"] == 1

    def test_fcgr3b_na1_na2_empty_codons(self, tmp_path: Path) -> None:
        """FCGR3B NA1/NA2 variant has empty codon fields, so no calls expected."""
        seq = "ACGT" * 100
        assembly = tmp_path / "assembly.fasta"
        write_fasta([("ctg1", seq)], assembly)

        gff_path = self._make_gff(tmp_path, [
            {"name": "FCGR3B", "seqid": "ctg1", "start": 1, "end": 100},
        ])
        out_dir = tmp_path / "output"

        result = annotate_fcr(assembly, gff_path, out_dir)

        # Empty codons should not produce variant calls
        assert "FCGR3B" not in result["variant_calls"]

    def test_output_dir_created(self, tmp_path: Path) -> None:
        assembly = tmp_path / "assembly.fasta"
        write_fasta([("ctg1", "ACGT")], assembly)
        gff_path = tmp_path / "empty.gff3"
        gff_path.write_text("##gff-version 3\n")
        out_dir = tmp_path / "deep" / "nested" / "output"

        annotate_fcr(assembly, gff_path, out_dir)

        assert out_dir.exists()
