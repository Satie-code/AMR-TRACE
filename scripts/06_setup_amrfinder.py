"""
AMR-TRACE | Pinned AMRFinderPlus installation, driver (milestone M3, part 1)

Installs AMRFinderPlus inside WSL2 at the versions declared in
configs/amrfinder.yaml, then PROVES that the versions on disk are the ones
declared.

WHY THE VERIFICATION STEP EXISTS
--------------------------------
"Pinned" is a claim about intent. Package resolvers substitute, mirrors lag,
and `amrfinder_update` fetches whatever is newest rather than whatever was
recorded in a config file. Any of those produces an annotation run that is
reproducible only by accident.

This script therefore treats the config as the declaration and the lock file
written inside WSL as the observation, and refuses to report success unless
they agree. Nothing downstream runs otherwise.

Usage (PowerShell, from the project root):
    .venv\\Scripts\\python.exe scripts\\06_setup_amrfinder.py
    .venv\\Scripts\\python.exe scripts\\06_setup_amrfinder.py --force
    .venv\\Scripts\\python.exe scripts\\06_setup_amrfinder.py --verify-only
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import yaml

sys.path.insert(0, str(Path(__file__).resolve().parent))
from wsl_bridge import WslError, check_distribution, run_wsl_script, to_wsl_path

PROJECT_ROOT = Path(__file__).resolve().parents[1]
CONFIG_PATH = PROJECT_ROOT / "configs" / "amrfinder.yaml"
SETUP_SCRIPT = Path(__file__).resolve().parent / "wsl" / "10_setup_amrfinder.sh"


def load_config() -> dict:
    with CONFIG_PATH.open(encoding="utf-8") as handle:
        return yaml.safe_load(handle)


def verify_lock(cfg: dict, lock_path: Path) -> list[str]:
    """Compare declared versions against the installed ones.

    Returns a list of human-readable mismatches; empty means agreement.
    """
    if not lock_path.exists():
        return [f"lock file {lock_path} does not exist, so nothing is verified"]

    with lock_path.open(encoding="utf-8") as handle:
        lock = json.load(handle)

    tool = cfg["tool"]
    problems: list[str] = []

    declared_tool = str(tool["version"])
    observed_tool = str(lock.get("amrfinder", {}).get("version", ""))
    if observed_tool != declared_tool:
        problems.append(
            f"AMRFinderPlus version: config declares {declared_tool!r}, "
            f"installation reports {observed_tool!r}"
        )

    declared_db = str(tool["database_version"])
    observed_db = str(lock.get("database", {}).get("version", ""))
    if observed_db != declared_db:
        problems.append(
            f"database version: config declares {declared_db!r}, "
            f"installation reports {observed_db!r}"
        )

    declared_major = str(tool["database_major"])
    observed_major = str(lock.get("database", {}).get("major", ""))
    if observed_major != declared_major:
        problems.append(
            f"database major version: config declares {declared_major!r}, "
            f"installation reports {observed_major!r}"
        )

    hits = lock.get("smoke_test", {}).get("hits_on_amr_cds_subset", 0)
    if not isinstance(hits, int) or hits <= 0:
        problems.append(
            "the installation's smoke test found no AMR genes in known AMR "
            "reference sequences, so it cannot be trusted to annotate genomes"
        )

    return problems


def describe(lock_path: Path) -> None:
    with lock_path.open(encoding="utf-8") as handle:
        lock = json.load(handle)

    print("Installed and verified")
    print("-" * 72)
    print(f"  distribution     : {lock['platform'].get('distribution', '?')}")
    print(f"  AMRFinderPlus    : {lock['amrfinder']['version']}")
    print(f"  database         : {lock['database']['version']} "
          f"(major {lock['database']['major']}, "
          f"format {lock['database'].get('format_version', '?')})")
    print(f"  database path    : {lock['database']['path']}")
    print(f"  environment      : {lock['amrfinder']['env_prefix']}")
    deps = lock.get("dependencies", {})
    print(f"  BLAST            : {deps.get('blast', '?')}")
    print(f"  HMMER            : {deps.get('hmmer', '?')}")
    for package in deps.get("packages", []):
        print(f"    - {package['name']:<22} {package['version']:<14} {package['build']}")
    print(f"  smoke test hits  : {lock.get('smoke_test', {}).get('hits_on_amr_cds_subset', '?')}")


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--force",
        action="store_true",
        help="rebuild the environment and re-download the database",
    )
    parser.add_argument(
        "--verify-only",
        action="store_true",
        help="check the existing lock file against the config without installing",
    )
    parser.add_argument(
        "--dry-run",
        action="store_true",
        help="print the WSL command that would run, and stop",
    )
    args = parser.parse_args()

    cfg = load_config()
    tool = cfg["tool"]
    lock_path = PROJECT_ROOT / cfg["outputs"]["version_lock"]

    print("AMR-TRACE | AMRFinderPlus setup")
    print("=" * 72)
    print(f"Declared : AMRFinderPlus {tool['version']}, "
          f"database {tool['database_major']}/{tool['database_version']}")
    print(f"Installer: {tool['installer']['name']} "
          f"{tool['installer']['version']} (checksum-pinned)")

    if not args.verify_only:
        try:
            print(f"WSL      : {check_distribution()}")
        except WslError as exc:
            print(f"\nERROR: {exc}", file=sys.stderr)
            return 2

        installer = tool["installer"]
        script_args = [
            "--amrfinder-version", str(tool["version"]),
            "--db-major", str(tool["database_major"]),
            "--db-version", str(tool["database_version"]),
            "--wsl-root", str(tool["wsl_root"]),
            "--lock-out", to_wsl_path(lock_path),
            "--installer-url", str(installer["url"]),
            "--installer-sha256", str(installer["sha256"]),
        ]
        if args.force:
            script_args.append("--force")

        if args.dry_run:
            print("\nWould run inside WSL:")
            print(f"  bash {to_wsl_path(SETUP_SCRIPT)} \\")
            print("       " + " \\\n       ".join(
                f"{script_args[i]} {script_args[i + 1]}"
                if i + 1 < len(script_args) and not script_args[i + 1].startswith("--")
                else script_args[i]
                for i in range(0, len(script_args), 2)
            ))
            return 0

        print("-" * 72)
        code = run_wsl_script(SETUP_SCRIPT, script_args, timeout=None)
        print("-" * 72)
        if code != 0:
            print(f"\nERROR: the WSL setup script exited with status {code}.",
                  file=sys.stderr)
            print("Nothing downstream should be run until this succeeds.",
                  file=sys.stderr)
            return code

    problems = verify_lock(cfg, lock_path)
    if problems:
        print("\nVERSION VERIFICATION FAILED", file=sys.stderr)
        for problem in problems:
            print(f"  - {problem}", file=sys.stderr)
        print(
            "\nThe installed versions are not the declared ones. Either correct\n"
            "configs/amrfinder.yaml to match what is installable, or re-run with\n"
            "--force. Do not run scripts/07_run_amrfinder.py until this agrees:\n"
            "the portal comparison in M3 is only interpretable when the tool and\n"
            "database versions are known exactly.",
            file=sys.stderr,
        )
        return 1

    print()
    describe(lock_path)
    print()
    print("NEXT STEP")
    print("-" * 72)
    print("scripts\\07_run_amrfinder.py --manifest pilot")
    return 0


if __name__ == "__main__":
    sys.exit(main())
