"""External tool management and subprocess wrappers."""

from __future__ import annotations

import re
import shutil
import subprocess
from dataclasses import dataclass
from pathlib import Path

from rich.console import Console
from rich.table import Table

console = Console()


@dataclass
class ToolStatus:
    """Status of an external tool check."""

    available: bool
    version: str | None = None
    meets_minimum: bool = False
    path: str | None = None


@dataclass
class ExternalTool:
    """Definition of an external tool dependency."""

    name: str
    command: str
    min_version: str
    version_flag: str = "--version"
    version_regex: str = r"(\d+\.\d+(?:\.\d+)?)"
    required: bool = True

    def check(self) -> ToolStatus:
        """Check if the tool is available and meets minimum version."""
        path = shutil.which(self.command)
        if path is None:
            return ToolStatus(available=False)

        try:
            result = subprocess.run(
                [self.command, self.version_flag],
                capture_output=True,
                text=True,
                timeout=10,
            )
            output = result.stdout + result.stderr
            match = re.search(self.version_regex, output)
            if match:
                version = match.group(1)
                meets = _version_gte(version, self.min_version)
                return ToolStatus(available=True, version=version, meets_minimum=meets, path=path)
            return ToolStatus(available=True, version=None, meets_minimum=False, path=path)
        except (subprocess.TimeoutExpired, OSError):
            return ToolStatus(available=False)


def _version_gte(version: str, minimum: str) -> bool:
    """Check if version >= minimum using tuple comparison."""

    def parse(v: str) -> tuple[int, ...]:
        return tuple(int(x) for x in v.split("."))

    return parse(version) >= parse(minimum)


REQUIRED_TOOLS = [
    ExternalTool("minimap2", "minimap2", "2.28"),
    ExternalTool("samtools", "samtools", "1.20", version_regex=r"samtools\s+(\d+\.\d+(?:\.\d+)?)"),
    ExternalTool("flye", "flye", "2.9.3"),
    ExternalTool("medaka", "medaka", "1.11"),
    ExternalTool("igblastn", "igblastn", "1.22"),
    ExternalTool("mosdepth", "mosdepth", "0.3.8"),
    ExternalTool("whatshap", "whatshap", "2.1"),
    ExternalTool("liftoff", "liftoff", "1.6"),
]

OPTIONAL_TOOLS = [
    ExternalTool("herro", "herro", "0.1", required=False),
    ExternalTool("dorado", "dorado", "0.5", required=False),
    ExternalTool("hifiasm", "hifiasm", "0.19", required=False),
    ExternalTool("canu", "canu", "2.2", required=False),
]


def check_all_tools() -> dict[str, ToolStatus]:
    """Check all tools and return status dict."""
    statuses: dict[str, ToolStatus] = {}
    for tool in REQUIRED_TOOLS + OPTIONAL_TOOLS:
        statuses[tool.name] = tool.check()
    return statuses


def print_tool_status(statuses: dict[str, ToolStatus]) -> None:
    """Print a Rich table of tool statuses."""
    table = Table(title="External Tool Status")
    table.add_column("Tool", style="bold")
    table.add_column("Status")
    table.add_column("Version")
    table.add_column("Min Version")
    table.add_column("Path")

    all_tools = {t.name: t for t in REQUIRED_TOOLS + OPTIONAL_TOOLS}
    for name, status in statuses.items():
        tool = all_tools.get(name)
        req = "required" if tool and tool.required else "optional"

        if not status.available:
            icon = "[red]missing[/red]"
        elif status.meets_minimum:
            icon = "[green]ok[/green]"
        else:
            icon = "[yellow]outdated[/yellow]"

        min_ver = tool.min_version if tool else "?"
        table.add_row(
            f"{name} ({req})",
            icon,
            status.version or "-",
            min_ver,
            status.path or "-",
        )

    console.print(table)


class CommandError(Exception):
    """Raised when an external command fails."""

    def __init__(self, cmd: list[str], returncode: int, stderr: str) -> None:
        self.cmd = cmd
        self.returncode = returncode
        self.stderr = stderr
        super().__init__(f"Command failed (rc={returncode}): {' '.join(cmd)}\n{stderr}")


def run_command(
    cmd: list[str],
    *,
    timeout: int = 3600,
    capture_output: bool = True,
    check: bool = True,
    cwd: Path | str | None = None,
    stdin_data: str | None = None,
    env: dict[str, str] | None = None,
) -> subprocess.CompletedProcess[str]:
    """Run an external command with error handling.

    Args:
        cmd: Command and arguments.
        timeout: Timeout in seconds.
        capture_output: Whether to capture stdout/stderr.
        check: Whether to raise on non-zero exit.
        cwd: Working directory.
        stdin_data: Data to pipe to stdin.
        env: Environment variables (merged with current env).

    Returns:
        CompletedProcess result.

    Raises:
        CommandError: If check=True and command returns non-zero.
    """
    import os

    full_env = None
    if env is not None:
        full_env = {**os.environ, **env}

    try:
        result = subprocess.run(
            cmd,
            capture_output=capture_output,
            text=True,
            timeout=timeout,
            cwd=cwd,
            input=stdin_data,
            env=full_env,
        )
    except subprocess.TimeoutExpired as e:
        raise CommandError(cmd, -1, f"Command timed out after {timeout}s") from e
    except FileNotFoundError as e:
        raise CommandError(cmd, -1, f"Command not found: {cmd[0]}") from e

    if check and result.returncode != 0:
        raise CommandError(cmd, result.returncode, result.stderr)

    return result


def run_pipeline(
    cmds: list[list[str]],
    *,
    timeout: int = 7200,
    cwd: Path | str | None = None,
) -> subprocess.CompletedProcess[str]:
    """Run a shell pipeline (cmd1 | cmd2 | ...).

    Args:
        cmds: List of commands, each a list of strings.
        timeout: Timeout in seconds.
        cwd: Working directory.

    Returns:
        CompletedProcess for the last command in the pipeline.
    """
    pipeline_str = " | ".join(" ".join(cmd) for cmd in cmds)
    try:
        result = subprocess.run(
            pipeline_str,
            shell=True,
            capture_output=True,
            text=True,
            timeout=timeout,
            cwd=cwd,
        )
    except subprocess.TimeoutExpired as e:
        raise CommandError(
            ["sh", "-c", pipeline_str],
            -1,
            f"Pipeline timed out after {timeout}s",
        ) from e

    if result.returncode != 0:
        raise CommandError(["sh", "-c", pipeline_str], result.returncode, result.stderr)

    return result
