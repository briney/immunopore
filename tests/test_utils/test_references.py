"""Tests for reference genome and database management."""

from __future__ import annotations

import hashlib
from pathlib import Path
from unittest.mock import MagicMock, patch

import pytest

from immunopore.utils.references import (
    DATABASE_SOURCES,
    DatabaseSource,
    build_igblast_db,
    build_minimap2_index,
    download_database,
    setup_all_databases,
    verify_reference,
)


class TestDatabaseSource:
    def test_database_sources_exist(self) -> None:
        assert "imgt_v" in DATABASE_SOURCES
        assert "ipd_hla" in DATABASE_SOURCES
        assert "ipd_kir" in DATABASE_SOURCES

    def test_source_has_required_fields(self) -> None:
        for key, source in DATABASE_SOURCES.items():
            assert source.name
            assert source.url
            assert source.filename

    def test_source_creation(self) -> None:
        source = DatabaseSource(
            name="test",
            url="https://example.com/test.fasta",
            filename="test.fasta",
            checksum="abc123",
            description="A test database",
        )
        assert source.name == "test"
        assert source.checksum == "abc123"


class TestVerifyReference:
    def test_file_not_exists(self, tmp_path: Path) -> None:
        result = verify_reference(tmp_path / "nonexistent.fasta")
        assert result is False

    def test_file_exists_no_checksum(self, tmp_path: Path) -> None:
        f = tmp_path / "ref.fasta"
        f.write_text(">seq1\nACGT\n")
        result = verify_reference(f)
        assert result is True

    def test_file_exists_checksum_match(self, tmp_path: Path) -> None:
        f = tmp_path / "ref.fasta"
        content = b">seq1\nACGT\n"
        f.write_bytes(content)
        expected = hashlib.sha256(content).hexdigest()

        result = verify_reference(f, expected)
        assert result is True

    def test_file_exists_checksum_mismatch(self, tmp_path: Path) -> None:
        f = tmp_path / "ref.fasta"
        f.write_bytes(b">seq1\nACGT\n")

        result = verify_reference(f, "wrong_checksum_abc123")
        assert result is False

    def test_empty_file_with_checksum(self, tmp_path: Path) -> None:
        f = tmp_path / "empty.fasta"
        f.write_bytes(b"")
        expected = hashlib.sha256(b"").hexdigest()

        result = verify_reference(f, expected)
        assert result is True


class TestBuildMinimap2Index:
    @patch("immunopore.utils.references.run_command")
    def test_basic_call(self, mock_cmd, tmp_path: Path) -> None:  # type: ignore[no-untyped-def]
        ref = tmp_path / "ref.fasta"
        ref.write_text(">chr1\nACGT\n")
        idx = tmp_path / "ref.mmi"

        result = build_minimap2_index(ref, idx)

        assert result == idx
        mock_cmd.assert_called_once()
        cmd = mock_cmd.call_args[0][0]
        assert cmd[0] == "minimap2"
        assert "-x" in cmd
        assert "map-ont" in cmd
        assert "-d" in cmd
        assert str(idx) in cmd
        assert str(ref) in cmd

    @patch("immunopore.utils.references.run_command")
    def test_custom_preset_and_threads(self, mock_cmd, tmp_path: Path) -> None:  # type: ignore[no-untyped-def]
        ref = tmp_path / "ref.fasta"
        ref.write_text(">chr1\nACGT\n")
        idx = tmp_path / "ref.mmi"

        build_minimap2_index(ref, idx, preset="lr:hq", threads=16)

        cmd = mock_cmd.call_args[0][0]
        assert "lr:hq" in cmd
        assert "16" in cmd


class TestBuildIgblastDb:
    @patch("immunopore.utils.references.run_command")
    def test_basic_call(self, mock_cmd, tmp_path: Path) -> None:  # type: ignore[no-untyped-def]
        fasta = tmp_path / "v_genes.fasta"
        fasta.write_text(">IGHV1-2*01\nACGT\n")
        out_dir = tmp_path / "db"

        result = build_igblast_db(fasta, out_dir)

        assert result == out_dir / "imgt_v"
        assert out_dir.exists()
        mock_cmd.assert_called_once()
        cmd = mock_cmd.call_args[0][0]
        assert cmd[0] == "makeblastdb"
        assert "-in" in cmd
        assert str(fasta) in cmd
        assert "-dbtype" in cmd
        assert "nucl" in cmd
        assert "-parse_seqids" in cmd

    @patch("immunopore.utils.references.run_command")
    def test_custom_db_type(self, mock_cmd, tmp_path: Path) -> None:  # type: ignore[no-untyped-def]
        fasta = tmp_path / "d_genes.fasta"
        fasta.write_text(">IGHD1-1*01\nACGT\n")
        out_dir = tmp_path / "db"

        result = build_igblast_db(fasta, out_dir, db_type="D", molecule="nucl")

        assert result == out_dir / "imgt_d"

    @patch("immunopore.utils.references.run_command")
    def test_creates_output_dir(self, mock_cmd, tmp_path: Path) -> None:  # type: ignore[no-untyped-def]
        fasta = tmp_path / "genes.fasta"
        fasta.write_text(">seq\nACGT\n")
        out_dir = tmp_path / "deep" / "nested" / "db"

        build_igblast_db(fasta, out_dir)

        assert out_dir.exists()


class TestDownloadDatabase:
    @patch("urllib.request.urlretrieve")
    def test_download_new_file(self, mock_urlretrieve, tmp_path: Path) -> None:  # type: ignore[no-untyped-def]
        source = DatabaseSource(
            name="test_db",
            url="https://example.com/test.fasta",
            filename="test.fasta",
        )
        out_dir = tmp_path / "databases"

        # urlretrieve should create the file
        def create_file(url: str, path: str) -> None:
            Path(path).write_text("data")

        mock_urlretrieve.side_effect = create_file

        result = download_database(source, out_dir)

        assert result == out_dir / "test.fasta"
        assert out_dir.exists()
        mock_urlretrieve.assert_called_once()

    @patch("urllib.request.urlretrieve")
    def test_skip_existing_valid_file(self, mock_urlretrieve, tmp_path: Path) -> None:  # type: ignore[no-untyped-def]
        out_dir = tmp_path / "databases"
        out_dir.mkdir(parents=True)
        existing = out_dir / "test.fasta"
        existing.write_text("existing data")

        source = DatabaseSource(
            name="test_db",
            url="https://example.com/test.fasta",
            filename="test.fasta",
            # No checksum -- file exists, so valid
        )

        result = download_database(source, out_dir)

        assert result == existing
        mock_urlretrieve.assert_not_called()

    @patch("urllib.request.urlretrieve")
    def test_overwrite_existing(self, mock_urlretrieve, tmp_path: Path) -> None:  # type: ignore[no-untyped-def]
        out_dir = tmp_path / "databases"
        out_dir.mkdir(parents=True)
        existing = out_dir / "test.fasta"
        existing.write_text("old data")

        source = DatabaseSource(
            name="test_db",
            url="https://example.com/test.fasta",
            filename="test.fasta",
        )

        def create_file(url: str, path: str) -> None:
            Path(path).write_text("new data")

        mock_urlretrieve.side_effect = create_file

        result = download_database(source, out_dir, overwrite=True)

        mock_urlretrieve.assert_called_once()

    @patch("urllib.request.urlretrieve")
    def test_checksum_mismatch_raises(self, mock_urlretrieve, tmp_path: Path) -> None:  # type: ignore[no-untyped-def]
        source = DatabaseSource(
            name="test_db",
            url="https://example.com/test.fasta",
            filename="test.fasta",
            checksum="expected_checksum_that_wont_match",
        )
        out_dir = tmp_path / "databases"

        def create_file(url: str, path: str) -> None:
            Path(path).write_text("data")

        mock_urlretrieve.side_effect = create_file

        with pytest.raises(ValueError, match="Checksum mismatch"):
            download_database(source, out_dir)

    @patch("urllib.request.urlretrieve")
    def test_checksum_valid(self, mock_urlretrieve, tmp_path: Path) -> None:  # type: ignore[no-untyped-def]
        content = b"valid data"
        expected_checksum = hashlib.sha256(content).hexdigest()

        source = DatabaseSource(
            name="test_db",
            url="https://example.com/test.fasta",
            filename="test.fasta",
            checksum=expected_checksum,
        )
        out_dir = tmp_path / "databases"

        def create_file(url: str, path: str) -> None:
            Path(path).write_bytes(content)

        mock_urlretrieve.side_effect = create_file

        result = download_database(source, out_dir)
        assert result == out_dir / "test.fasta"


class TestSetupAllDatabases:
    @patch("immunopore.utils.references.download_database")
    def test_all_databases(self, mock_download, tmp_path: Path) -> None:  # type: ignore[no-untyped-def]
        mock_download.side_effect = lambda source, out_dir, **kwargs: out_dir / source.filename

        results = setup_all_databases(tmp_path)

        assert "imgt" in results
        assert "hla" in results
        assert "kir" in results
        assert mock_download.call_count == 3

    @patch("immunopore.utils.references.download_database")
    def test_selective_databases(self, mock_download, tmp_path: Path) -> None:  # type: ignore[no-untyped-def]
        mock_download.side_effect = lambda source, out_dir, **kwargs: out_dir / source.filename

        results = setup_all_databases(tmp_path, imgt=True, hla=False, kir=False)

        assert "imgt" in results
        assert "hla" not in results
        assert "kir" not in results
        assert mock_download.call_count == 1

    @patch("immunopore.utils.references.download_database")
    def test_no_databases(self, mock_download, tmp_path: Path) -> None:  # type: ignore[no-untyped-def]
        results = setup_all_databases(tmp_path, imgt=False, hla=False, kir=False)

        assert results == {}
        mock_download.assert_not_called()

    @patch("immunopore.utils.references.download_database")
    def test_only_kir(self, mock_download, tmp_path: Path) -> None:  # type: ignore[no-untyped-def]
        mock_download.side_effect = lambda source, out_dir, **kwargs: out_dir / source.filename

        results = setup_all_databases(tmp_path, imgt=False, hla=False, kir=True)

        assert "kir" in results
        assert len(results) == 1
