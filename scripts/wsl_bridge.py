"""
AMR-TRACE | Windows-to-WSL2 bridge

AMRFinderPlus, Mash and PopPUNK are Linux/bioconda tools with no Windows
builds, so part of this pipeline necessarily runs inside WSL2 while the rest
runs under Windows Python. This module is the single place that crosses that
boundary.

Keeping it in one module has a practical reason: the Windows/WSL path
translation and the subprocess quoting are the two things that break silently.
A mistranslated path makes a script read an empty directory and report "0
genomes processed" rather than failing, which is the worst possible outcome
for a data pipeline.

Everything here is pure except `run_wsl_script`, so the path translation is
unit-testable without WSL being present.
"""

from __future__ import annotations

import re
import shutil
import subprocess
import sys
from pathlib import Path, PureWindowsPath

# WSL mounts fixed drives under /mnt/<lowercase drive letter>.
_DRIVE = re.compile(r"^([A-Za-z]):[\\/]")


class WslError(RuntimeError):
    """Raised when WSL is absent, misconfigured, or a WSL command fails."""


def to_wsl_path(path: str | Path) -> str:
    """Translate an absolute Windows path to its WSL /mnt/<drive> equivalent.

    >>> to_wsl_path(r"C:\\Material\\Repo\\AMR-TRACE\\configs\\x.yaml")
    '/mnt/c/Material/Repo/AMR-TRACE/configs/x.yaml'
    >>> to_wsl_path("/mnt/c/already/posix")
    '/mnt/c/already/posix'

    A relative path is rejected rather than guessed at: resolving it against
    the wrong working directory is exactly the silent failure this module
    exists to prevent.
    """
    text = str(path)
    if text.startswith("/"):
        return text
    match = _DRIVE.match(text)
    if not match:
        raise ValueError(
            f"expected an absolute Windows path such as C:\\dir\\file, got {text!r}"
        )
    drive = match.group(1).lower()
    rest = PureWindowsPath(text).as_posix()
    # PureWindowsPath.as_posix() keeps the drive prefix ("C:/dir"); drop it.
    rest = rest[2:].lstrip("/")
    return f"/mnt/{drive}/{rest}"


def wsl_executable() -> str:
    """Locate wsl.exe, or explain what to do if it is missing."""
    found = shutil.which("wsl") or shutil.which("wsl.exe")
    if not found:
        raise WslError(
            "wsl.exe was not found on PATH.\n"
            "WSL2 with Ubuntu 24.04 is required for the AMRFinderPlus steps.\n"
            "Check the installation with:  wsl -l -v"
        )
    return found


def check_distribution(expected: str = "Ubuntu") -> str:
    """Return the default WSL distribution's PRETTY_NAME.

    Raises if WSL cannot be reached at all. Does not enforce a particular
    distribution -- the scripts only need a glibc Linux with bash, curl and
    python3 -- but records what was used so results stay attributable.
    """
    exe = wsl_executable()
    try:
        result = subprocess.run(
            [exe, "-e", "bash", "-lc", "cat /etc/os-release"],
            capture_output=True,
            text=True,
            timeout=120,
            check=False,
        )
    except (OSError, subprocess.TimeoutExpired) as exc:
        raise WslError(f"could not run a command inside WSL: {exc}") from exc

    if result.returncode != 0:
        raise WslError(
            "WSL is installed but a command inside it failed:\n"
            f"{result.stderr.strip() or result.stdout.strip()}"
        )

    for line in result.stdout.splitlines():
        if line.startswith("PRETTY_NAME="):
            return line.split("=", 1)[1].strip().strip('"')
    return "unknown"


def run_wsl_script(
    script: Path,
    args: list[str],
    *,
    stream: bool = True,
    timeout: int | None = None,
) -> int:
    """Run a bash script that lives in the Windows repo, inside WSL.

    `args` are passed as separate argv entries, so no shell quoting is
    involved and a value containing a space or a quote cannot alter the
    command. Output is streamed to this process's stdout so a long install or
    annotation run is visible while it happens rather than only afterwards.
    """
    exe = wsl_executable()
    command = [exe, "-e", "bash", to_wsl_path(script), *args]

    if not stream:
        result = subprocess.run(
            command, capture_output=True, text=True, timeout=timeout, check=False
        )
        sys.stdout.write(result.stdout)
        sys.stderr.write(result.stderr)
        return result.returncode

    with subprocess.Popen(
        command,
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        text=True,
        bufsize=1,
        encoding="utf-8",
        errors="replace",
    ) as process:
        assert process.stdout is not None
        for line in process.stdout:
            sys.stdout.write(line)
            sys.stdout.flush()
    return process.returncode


if __name__ == "__main__":
    print(f"wsl.exe       : {wsl_executable()}")
    print(f"distribution  : {check_distribution()}")
    print(f"path example  : {to_wsl_path(Path(__file__).resolve())}")
