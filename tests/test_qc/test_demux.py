"""Tests for demultiplexing and sample sheet handling."""

from __future__ import annotations

from pathlib import Path

import pytest
import yaml

from immunopore.qc.demux import SampleSheet, catalog_pre_demuxed


class TestSampleSheet:
    def test_from_yaml(self, tmp_path: Path) -> None:
        data = {
            "samples": [
                {"name": "donor_001", "barcode": "barcode01", "metadata": {"tissue": "PBMC"}},
                {"name": "donor_002", "barcode": "barcode02"},
            ]
        }
        path = tmp_path / "samples.yaml"
        with open(path, "w") as f:
            yaml.dump(data, f)

        sheet = SampleSheet.from_yaml(path)
        assert len(sheet.samples) == 2
        assert sheet.samples[0].name == "donor_001"
        assert sheet.samples[0].metadata["tissue"] == "PBMC"

    def test_from_csv(self, tmp_path: Path) -> None:
        csv_content = "name,barcode,tissue\ndonor_001,barcode01,PBMC\ndonor_002,barcode02,blood\n"
        path = tmp_path / "samples.csv"
        path.write_text(csv_content)

        sheet = SampleSheet.from_csv(path)
        assert len(sheet.samples) == 2
        assert sheet.samples[0].barcode == "barcode01"

    def test_load_auto_yaml(self, tmp_path: Path) -> None:
        data = {"samples": [{"name": "s1", "barcode": "bc01"}]}
        path = tmp_path / "samples.yml"
        with open(path, "w") as f:
            yaml.dump(data, f)
        sheet = SampleSheet.load(path)
        assert len(sheet.samples) == 1

    def test_load_unsupported(self, tmp_path: Path) -> None:
        path = tmp_path / "samples.txt"
        path.write_text("data")
        with pytest.raises(ValueError, match="Unsupported"):
            SampleSheet.load(path)

    def test_barcode_map(self) -> None:
        sheet = SampleSheet(samples=[
            {"name": "s1", "barcode": "bc01"},
            {"name": "s2", "barcode": "bc02"},
        ])
        bmap = sheet.get_barcode_map()
        assert bmap == {"bc01": "s1", "bc02": "s2"}

    def test_validate_barcodes(self) -> None:
        sheet = SampleSheet(samples=[
            {"name": "s1", "barcode": "bc01"},
            {"name": "s2", "barcode": "bc99"},
        ])
        missing = sheet.validate_barcodes({"bc01", "bc02", "bc03"})
        assert missing == ["bc99"]


class TestCatalogPreDemuxed:
    def test_flat_files(self, tmp_path: Path) -> None:
        (tmp_path / "barcode01.fastq").write_text("@r1\nACGT\n+\nIIII\n")
        (tmp_path / "barcode02.fastq.gz").write_text("fake_gz")

        catalog = catalog_pre_demuxed(tmp_path)
        assert "barcode01" in catalog
        assert "barcode02" in catalog

    def test_subdirectories(self, tmp_path: Path) -> None:
        bc_dir = tmp_path / "barcode01"
        bc_dir.mkdir()
        (bc_dir / "reads.fastq").write_text("@r1\nACGT\n+\nIIII\n")

        catalog = catalog_pre_demuxed(tmp_path)
        assert "barcode01" in catalog
