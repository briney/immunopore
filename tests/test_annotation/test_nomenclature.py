"""Tests for provisional naming."""

from __future__ import annotations

from immunopore.novel_alleles.nomenclature import assign_provisional_name


class TestAssignProvisionalName:
    def test_first_name(self) -> None:
        name = assign_provisional_name("IGHV1-69")
        assert name == "IGHV1-69*novel_01"

    def test_collision_avoidance(self) -> None:
        existing = {"IGHV1-69*novel_01", "IGHV1-69*novel_02"}
        name = assign_provisional_name("IGHV1-69", existing)
        assert name == "IGHV1-69*novel_03"

    def test_different_genes(self) -> None:
        name1 = assign_provisional_name("IGHV1-69")
        name2 = assign_provisional_name("IGHV3-30")
        assert name1 == "IGHV1-69*novel_01"
        assert name2 == "IGHV3-30*novel_01"
