"""Shared test fixtures for ImmunoPore."""

from __future__ import annotations

from pathlib import Path

import pytest


@pytest.fixture
def fixtures_dir() -> Path:
    """Path to test fixtures directory."""
    return Path(__file__).parent / "fixtures"


@pytest.fixture
def tmp_output(tmp_path: Path) -> Path:
    """Temporary output directory for test results."""
    out = tmp_path / "output"
    out.mkdir()
    return out
