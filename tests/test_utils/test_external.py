"""Tests for external tool management."""

from __future__ import annotations

from unittest.mock import patch

from immunopore.utils.external import (
    CommandError,
    ExternalTool,
    ToolStatus,
    _version_gte,
    run_command,
)

import pytest


class TestVersionComparison:
    def test_equal(self) -> None:
        assert _version_gte("2.28", "2.28")

    def test_greater(self) -> None:
        assert _version_gte("2.29", "2.28")

    def test_less(self) -> None:
        assert not _version_gte("2.27", "2.28")

    def test_three_part(self) -> None:
        assert _version_gte("2.9.3", "2.9.3")
        assert _version_gte("2.10.0", "2.9.3")
        assert not _version_gte("2.9.2", "2.9.3")


class TestExternalTool:
    def test_check_missing_tool(self) -> None:
        tool = ExternalTool("fake_tool", "nonexistent_binary_xyz", "1.0")
        status = tool.check()
        assert not status.available

    @patch("immunopore.utils.external.shutil.which", return_value="/usr/bin/minimap2")
    @patch("immunopore.utils.external.subprocess.run")
    def test_check_available_tool(self, mock_run, mock_which) -> None:  # type: ignore[no-untyped-def]
        mock_run.return_value.stdout = "2.28-r1209"
        mock_run.return_value.stderr = ""
        mock_run.return_value.returncode = 0

        tool = ExternalTool("minimap2", "minimap2", "2.28")
        status = tool.check()
        assert status.available
        assert status.version == "2.28"
        assert status.meets_minimum

    @patch("immunopore.utils.external.shutil.which", return_value="/usr/bin/samtools")
    @patch("immunopore.utils.external.subprocess.run")
    def test_check_outdated_tool(self, mock_run, mock_which) -> None:  # type: ignore[no-untyped-def]
        mock_run.return_value.stdout = ""
        mock_run.return_value.stderr = "samtools 1.18"
        mock_run.return_value.returncode = 0

        tool = ExternalTool(
            "samtools", "samtools", "1.20",
            version_regex=r"samtools\s+(\d+\.\d+(?:\.\d+)?)",
        )
        status = tool.check()
        assert status.available
        assert status.version == "1.18"
        assert not status.meets_minimum


class TestRunCommand:
    def test_successful_command(self) -> None:
        result = run_command(["echo", "hello"])
        assert result.stdout.strip() == "hello"
        assert result.returncode == 0

    def test_failed_command(self) -> None:
        with pytest.raises(CommandError) as exc_info:
            run_command(["false"])
        assert exc_info.value.returncode != 0

    def test_missing_command(self) -> None:
        with pytest.raises(CommandError):
            run_command(["nonexistent_binary_xyz"])

    def test_check_false(self) -> None:
        result = run_command(["false"], check=False)
        assert result.returncode != 0
