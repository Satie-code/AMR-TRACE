"""
AMR-TRACE | M5 lineage tooling setup (Windows side)

Crosses into WSL2 once, through scripts/wsl_bridge.py, to build and verify the
pinned environment holding mash, PopPUNK and mlst. Then re-reads the lock file
the shell script wrote and checks it independently, so a lock that disagrees
with configs/lineage.yaml is caught on this side too.

Usage (PowerShell, from the project root):
    .venv\\Scripts\\python.exe scripts\\12_setup_lineage.py
    .venv\\Scripts\\python.exe scripts\\12_setup_lineage.py --verify-only
    .venv\\Scripts\\python.exe scripts\\12_setup_lineage.py --force
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import yaml

PROJECT_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(PROJECT_ROOT / "scripts"))

from wsl_bridge import (  # noqa: E402
    WslError,
    check_distribution,
    run_wsl_script,
    to_wsl_path,
)

CONFIG_PATH = PROJECT_ROOT / "configs" / "lineage.yaml"
SETUP_SCRIPT = PROJECT_ROOT / "scripts" / "wsl" / "12_setup_lineage.sh"


def verify_lock(cfg: dict, lock_path: Path) -> list[str]:
    """Return the reasons the lock file does not satisfy the config.

    The shell script already refuses to write a lock on a version mismatch.
    This is the independent second check: it catches a lock left behind by an
    earlier run with different pins, which the shell script would never see
    because it would not have been asked to rebuild.
    """
    if not lock_path.exists():
        return [f"{lock_path.name} does not exist; run without --verify-only"]

    try:
        lock = json.loads(lock_path.read_text(encoding="utf-8"))
    except (json.JSONDecodeError, OSError) as error:
        return [f"{lock_path.name} could not be read: {error}"]

    problems: list[str] = []
    declared = cfg["tool"]["packages"]
    tools = lock.get("tools") or {}

    for name, want in declared.items():
        entry = tools.get(name)
        if entry is None:
            problems.append(f"the lock records no {name} at all")
            continue
        if str(entry.get("declared")) != str(want):
            problems.append(
                f"{name}: configs/lineage.yaml pins {want}, the lock was written "
                f"for {entry.get('declared')}"
            )
        if str(entry.get("observed")) != str(want):
            problems.append(
                f"{name}: configs/lineage.yaml pins {want}, the environment has "
                f"{entry.get('observed')}"
            )

    if not lock.get("declared_versions_verified_against_installed"):
        problems.append("the lock does not record a successful version check")

    smoke = lock.get("smoke_test") or {}
    if not smoke.get("passed"):
        problems.append("the lock does not record a passing mash smoke test")
    elif smoke.get("self_distance") != 0.0:
        problems.append(
            f"the smoke test recorded a self-distance of {smoke.get('self_distance')}, "
            "not 0"
        )

    mlst = tools.get("mlst") or {}
    if not mlst.get("schemes_present"):
        problems.append("the lock records no MLST schemes in the bundled database")

    expected_env = cfg["tool"]["env_name"]
    actual_env = (lock.get("environment") or {}).get("name")
    if actual_env != expected_env:
        problems.append(
            f"the lock is for environment {actual_env!r}, the config names "
            f"{expected_env!r}"
        )
    return problems


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--force", action="store_true",
                        help="rebuild the environment from scratch")
    parser.add_argument("--verify-only", action="store_true",
                        help="check the existing lock and environment, install nothing")
    parser.add_argument("--dry-run", action="store_true",
                        help="print the WSL command that would run, then stop")
    args = parser.parse_args()

    with CONFIG_PATH.open(encoding="utf-8") as handle:
        cfg = yaml.safe_load(handle)

    lock_path = PROJECT_ROOT / cfg["outputs"]["version_lock"]
    packages = cfg["tool"]["packages"]

    print("AMR-TRACE | M5 lineage tooling")
    print("=" * 72)
    print(f"Declared : " + ", ".join(f"{k} {v}" for k, v in sorted(packages.items())))
    print(f"Env name : {cfg['tool']['env_name']}")
    print(f"Lock     : {lock_path.relative_to(PROJECT_ROOT)}")

    if args.verify_only:
        problems = verify_lock(cfg, lock_path)
        if problems:
            print("\nFAILED verification:", file=sys.stderr)
            for problem in problems:
                print(f"  - {problem}", file=sys.stderr)
            return 1
        print("\nThe lock file matches the config and records a passing smoke test.")
        return 0

    if not SETUP_SCRIPT.exists():
        print(f"ERROR: {SETUP_SCRIPT} is missing", file=sys.stderr)
        return 2

    arguments = [
        # Passed unchanged: the shell script expands a leading "~" itself,
        # because these arguments do not go through a shell.
        "--wsl-root", str(cfg["tool"]["wsl_root"]),
        "--env-name", cfg["tool"]["env_name"],
        "--mash-version", str(packages["mash"]),
        "--poppunk-version", str(packages["poppunk"]),
        "--mlst-version", str(packages["mlst"]),
        "--lock-out", to_wsl_path(lock_path),
    ]
    if args.force:
        arguments.append("--force")

    if args.dry_run:
        print("\nWould run in WSL:")
        print(f"  bash {to_wsl_path(SETUP_SCRIPT)} " + " ".join(arguments))
        return 0

    try:
        check_distribution()
        print(f"\nAbout {cfg['tool']['approximate_download_mb']} MB of download "
              "on a first run; most of it is PopPUNK's dependencies.\n")
        code = run_wsl_script(SETUP_SCRIPT, arguments)
    except WslError as error:
        print(f"ERROR: {error}", file=sys.stderr)
        return 2

    if code != 0:
        print(f"\nThe WSL setup script exited {code}. No lock file was written, so "
              "no downstream script will run against this environment.",
              file=sys.stderr)
        return code

    problems = verify_lock(cfg, lock_path)
    if problems:
        print("\nThe setup script succeeded but its lock does not satisfy the "
              "config:", file=sys.stderr)
        for problem in problems:
            print(f"  - {problem}", file=sys.stderr)
        return 1

    lock = json.loads(lock_path.read_text(encoding="utf-8"))
    print("\nVerified. Installed and confirmed:")
    for name, entry in sorted((lock.get("tools") or {}).items()):
        print(f"  {name:<9} {entry.get('observed')}")
    smoke = lock.get("smoke_test") or {}
    print(f"  mash smoke test: self {smoke.get('self_distance')}, "
          f"shuffled {smoke.get('shuffled_distance')}")
    print("\nNEXT STEP")
    print("-" * 72)
    print("scripts\\13_lineage_evaluate.py --manifest pilot")
    return 0


if __name__ == "__main__":
    sys.exit(main())
