"""Tests for pipeline configuration."""

from __future__ import annotations

from pathlib import Path

import pytest
import yaml

from immunopore.config import PipelineConfig, _deep_merge, load_config


class TestDeepMerge:
    def test_simple_merge(self) -> None:
        base = {"a": 1, "b": 2}
        override = {"b": 3, "c": 4}
        result = _deep_merge(base, override)
        assert result == {"a": 1, "b": 3, "c": 4}

    def test_nested_merge(self) -> None:
        base = {"qc": {"min_quality": 10, "max_length": 200000}}
        override = {"qc": {"min_quality": 20}}
        result = _deep_merge(base, override)
        assert result["qc"]["min_quality"] == 20
        assert result["qc"]["max_length"] == 200000

    def test_does_not_mutate_base(self) -> None:
        base = {"a": {"b": 1}}
        override = {"a": {"b": 2}}
        _deep_merge(base, override)
        assert base["a"]["b"] == 1


class TestLoadConfig:
    def test_load_defaults(self) -> None:
        config = load_config()
        assert isinstance(config, PipelineConfig)
        assert config.threads == 8
        assert config.qc.min_read_length == 1000

    def test_loci_loaded(self) -> None:
        config = load_config()
        assert "IGH" in config.loci
        assert config.loci["IGH"].chrom == "chr14"
        assert "IGHV" in config.loci["IGH"].subloci

    def test_user_override(self, tmp_path: Path) -> None:
        override = {"threads": 16, "qc": {"min_quality": 20}}
        override_file = tmp_path / "custom.yaml"
        with open(override_file, "w") as f:
            yaml.dump(override, f)

        config = load_config(str(override_file))
        assert config.threads == 16
        assert config.qc.min_quality == 20
        # Non-overridden values preserved
        assert config.qc.min_read_length == 1000

    def test_locus_size_property(self) -> None:
        config = load_config()
        igh = config.loci["IGH"]
        assert igh.size == igh.end - igh.start
        assert igh.size > 0


class TestPipelineConfig:
    def test_default_construction(self) -> None:
        config = PipelineConfig()
        assert config.threads == 8
        assert config.assembly.assembler == "flye"
        assert config.novel_alleles.min_confidence == pytest.approx(0.7)
