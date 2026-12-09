"""
AMR-TRACE | AMRFinderPlus annotation, driver (milestone M3, part 3)

Runs the pinned AMRFinderPlus installation over a manifest of genomes and
verifies that every genome produced a result.

EVERY GENOME IS ANNOTATED, INCLUDING QC FAILURES
------------------------------------------------
The QC gate is applied when the feature matrix is built, not here. Two
reasons:

1. Annotation is the expensive step and the gate is a threshold in a config
   file. Annotating only the genomes that currently pass would mean
   re-annotating every time a threshold is reconsidered, which in practice
   means the threshold never gets reconsidered.

2. Keeping the annotations for failed genomes makes a real question
   answerable: do fragmented assemblies lose AMR genes? That is a
   measurement, and it is the evidence base for the QC threshold. Discarding
   those genomes before measuring would leave the threshold as an assertion.

The versions used are read from configs/amrfinder_versions.lock.json -- what
is installed -- not from configs/amrfinder.yaml, which is what we intended to
install. Script 06 is responsible for proving the two agree; this script
refuses to run if the lock file is absent.

Usage (PowerShell, from the project root):
    .venv\\Scripts\\python.exe scripts\\07_run_amrfinder.py --manifest pilot
    .venv\\Scripts\\python.exe scripts\\07_run_amrfinder.py --manifest pilot --force
    .venv\\Scripts\\python.exe scripts\\07_run_amrfinder.py --manifest full --jobs 4
"""

from __future__ import annotations

import argparse
import json
import re
import sys
from pathlib import Path

import pandas as pd
import yaml

sys.path.insert(0, str(Path(__file__).resolve().parent))
from wsl_bridge import WslError, check_distribution, run_wsl_script, to_wsl_path

PROJECT_ROOT = Path(__file__).resolve().parents[1]
CONFIG_PATH = PROJECT_ROOT / "configs" / "amrfinder.yaml"
GENOME_DIR = PROJECT_ROOT / "data" / "raw" / "genomes"
RUN_SCRIPT = Path(__file__).resolve().parent / "wsl" / "11_run_amrfinder.sh"

MANIFESTS = {
    "pilot": PROJECT_ROOT / "data" / "metadata" / "pilot_manifest.tsv",
    "full": PROJECT_ROOT / "data" / "metadata" / "assembly_manifest.tsv",
}

# Accessions are used to build output filenames, so they are validated before
# they reach a path. They are not locally authored values: they originate in
# the AMR Portal's `assembly_ID` column, read over the network from a remote
# Parquet file, and flow through cohort.csv into the manifests. A value
# containing a slash or `..` would place output outside the intended
# directory, and one containing whitespace would be split into two arguments
# by the shell runner.
#
# The NCBI assembly accession shape, required exactly: GCA_001284865.1 or
# GCF_000005845.2. Checked against the whole cohort -- all 8,172 accessions in
# cohort.csv match -- so nothing legitimate is excluded by being strict here.
#
# An earlier version allowed any filename-safe string, on the reasoning that a
# future format change should not break the pipeline. That is the wrong
# trade-off for this project: if NCBI's accession format changes, stopping
# with a clear message is better than annotating 8,170 genomes into filenames
# nobody expected. Being strict also removes any possibility of an accession
# colliding with a control filename.
SAFE_ACCESSION = re.compile(r"^GC[AF]_[0-9]{9}\.[0-9]+$")


def validate_accessions(accessions: list[str]) -> list[str]:
    """Return the accessions that are not well-formed NCBI assembly accessions."""
    return [
        accession
        for accession in accessions
        if not SAFE_ACCESSION.fullmatch(str(accession))
    ]


def load_config() -> dict:
    with CONFIG_PATH.open(encoding="utf-8") as handle:
        return yaml.safe_load(handle)


def load_lock(cfg: dict) -> dict:
    lock_path = PROJECT_ROOT / cfg["outputs"]["version_lock"]
    if not lock_path.exists():
        raise SystemExit(
            f"ERROR: {lock_path.relative_to(PROJECT_ROOT)} does not exist.\n"
            "Run scripts/06_setup_amrfinder.py first: it installs the pinned\n"
            "versions and proves they are the ones declared in the config."
        )
    with lock_path.open(encoding="utf-8") as handle:
        return json.load(handle)


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--manifest", choices=sorted(MANIFESTS), default="pilot")
    parser.add_argument("--jobs", type=int, default=None, help="override config jobs")
    parser.add_argument("--threads", type=int, default=None, help="override config threads")
    parser.add_argument(
        "--force", action="store_true", help="re-annotate genomes that already have output"
    )
    parser.add_argument("--dry-run", action="store_true")
    args = parser.parse_args()

    cfg = load_config()
    lock = load_lock(cfg)
    run_cfg = cfg["run"]

    manifest_path = MANIFESTS[args.manifest]
    if not manifest_path.exists():
        print(f"ERROR: {manifest_path} does not exist.", file=sys.stderr)
        return 2

    manifest = pd.read_csv(manifest_path, sep="\t", dtype=str)

    unsafe = validate_accessions(manifest["assembly_id"].tolist())
    if unsafe:
        print(
            f"ERROR: {len(unsafe)} accession(s) in "
            f"{manifest_path.relative_to(PROJECT_ROOT)} are not well-formed NCBI "
            "assembly accessions:",
            file=sys.stderr,
        )
        for accession in unsafe[:10]:
            print(f"  {accession!r}", file=sys.stderr)
        print(
            "\nExpected the shape GCA_001284865.1 or GCF_000005845.2.\n"
            "These values come from the AMR Portal's assembly_ID column, read over\n"
            "the network, and they are used to build output filenames. Fix the\n"
            "cohort before annotating rather than relaxing this check.",
            file=sys.stderr,
        )
        return 2

    out_dir = PROJECT_ROOT / cfg["outputs"]["raw_dir"]
    annotations_dir = PROJECT_ROOT / cfg["outputs"]["annotations_dir"]
    out_dir.mkdir(parents=True, exist_ok=True)
    annotations_dir.mkdir(parents=True, exist_ok=True)

    # Build the accession -> genome path list, in WSL path form.
    rows: list[tuple[str, str]] = []
    missing: list[str] = []
    for accession in manifest["assembly_id"]:
        genome = GENOME_DIR / f"{accession}.fna.gz"
        if not genome.exists():
            missing.append(accession)
            continue
        rows.append((accession, to_wsl_path(genome)))

    if missing:
        print(
            f"ERROR: {len(missing)} genome file(s) missing from "
            f"{GENOME_DIR.relative_to(PROJECT_ROOT)}; run script 05 first:",
            file=sys.stderr,
        )
        for accession in missing[:10]:
            print(f"  {accession}", file=sys.stderr)
        return 2

    list_path = out_dir / f"genome_list_{args.manifest}.tsv"
    with list_path.open("w", encoding="utf-8", newline="\n") as handle:
        for accession, path in rows:
            handle.write(f"{accession}\t{path}\n")

    threads = args.threads if args.threads is not None else int(run_cfg["threads"])
    jobs = args.jobs if args.jobs is not None else int(run_cfg["jobs"])

    script_args = [
        "--env-prefix", lock["amrfinder"]["env_prefix"],
        "--db", lock["database"]["path"],
        "--genome-list", to_wsl_path(list_path),
        "--out-dir", to_wsl_path(out_dir),
        "--annotation-dir", to_wsl_path(annotations_dir),
        "--threads", str(threads),
        "--jobs", str(jobs),
    ]
    if run_cfg.get("organism"):
        script_args += ["--organism", str(run_cfg["organism"])]
    if run_cfg.get("plus"):
        script_args += ["--plus"]
    if run_cfg.get("ident_min") is not None:
        script_args += ["--ident-min", str(run_cfg["ident_min"])]
    if run_cfg.get("coverage_min") is not None:
        script_args += ["--coverage-min", str(run_cfg["coverage_min"])]
    if args.force:
        script_args += ["--force"]

    print("AMR-TRACE | AMRFinderPlus annotation")
    print("=" * 72)
    print(f"Manifest  : {manifest_path.relative_to(PROJECT_ROOT)} ({len(rows)} genomes)")
    print(f"Tool      : AMRFinderPlus {lock['amrfinder']['version']}")
    print(f"Database  : {lock['database']['version']}")
    print(f"Organism  : {run_cfg.get('organism') or 'none'}  "
          f"(--plus: {bool(run_cfg.get('plus'))})")
    print(f"Output    : {out_dir.relative_to(PROJECT_ROOT)}")

    if args.dry_run:
        print("\nWould run inside WSL:")
        print(f"  bash {to_wsl_path(RUN_SCRIPT)} \\")
        print("       " + " ".join(script_args))
        return 0

    try:
        print(f"WSL       : {check_distribution()}")
    except WslError as exc:
        print(f"\nERROR: {exc}", file=sys.stderr)
        return 2

    print("-" * 72)
    code = run_wsl_script(RUN_SCRIPT, script_args, timeout=None)
    print("-" * 72)
    if code != 0:
        print(f"\nERROR: the annotation script exited with status {code}.", file=sys.stderr)
        return code

    # -----------------------------------------------------------------------
    # Verify: one output per genome, one ledger row per genome, no failures.
    # -----------------------------------------------------------------------
    ledger_path = out_dir / "run_ledger.tsv"
    if not ledger_path.exists():
        print("ERROR: no run ledger was written.", file=sys.stderr)
        return 1

    ledger = pd.read_csv(ledger_path, sep="\t", dtype=str)
    # A resumed run appends; keep the last row per accession.
    ledger = ledger.drop_duplicates(subset="assembly_id", keep="last")
    ledger["n_hits"] = pd.to_numeric(ledger["n_hits"], errors="coerce")
    ledger["seconds"] = pd.to_numeric(ledger["seconds"], errors="coerce")

    expected = {accession for accession, _ in rows}
    # Safe to glob now: this directory holds per-genome outputs and nothing
    # else. The control files live one level up.
    produced = {path.stem for path in annotations_dir.glob("*.tsv")} & expected
    no_output = sorted(expected - produced)
    failed = ledger[ledger["status"] != "ok"]

    problems: list[str] = []
    if no_output:
        problems.append(f"{len(no_output)} genome(s) produced no output file")
    if len(failed):
        problems.append(f"{len(failed)} genome(s) recorded a non-ok status")

    print(f"\nOutputs   : {len(produced)}/{len(expected)}")
    done = ledger[ledger["status"] == "ok"]
    if len(done):
        print(f"Hits      : total {int(done['n_hits'].sum())}, "
              f"median {done['n_hits'].median():.1f} per genome, "
              f"range {int(done['n_hits'].min())}-{int(done['n_hits'].max())}")
        print(f"Runtime   : median {done['seconds'].median():.2f} s/genome")
        zero = int((done["n_hits"] == 0).sum())
        print(f"Zero-hit  : {zero} genome(s) with no elements reported")

    if problems:
        print("\nPROBLEMS", file=sys.stderr)
        for problem in problems:
            print(f"  - {problem}", file=sys.stderr)
        for accession in no_output[:10]:
            print(f"    no output: {accession}", file=sys.stderr)
        for _, row in failed.head(10).iterrows():
            print(f"    {row['assembly_id']}: {row['status']} "
                  f"(exit {row['exit_status']}); see "
                  f"{(out_dir / 'logs' / (row['assembly_id'] + '.log')).relative_to(PROJECT_ROOT)}",
                  file=sys.stderr)
        print(
            "\nDo not build the feature matrix yet. A genome with no output is\n"
            "not a genome with no AMR genes, and script 09 cannot tell the\n"
            "difference once the distinction is lost.",
            file=sys.stderr,
        )
        return 1

    print("\nNEXT STEP")
    print("-" * 72)
    print(f"scripts\\09_build_features.py --manifest {args.manifest}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
