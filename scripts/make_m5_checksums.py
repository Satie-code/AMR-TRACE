"""Write SHA-256 checksums for every M5 deliverable.

Run from the repository root:

    .venv\\Scripts\\python.exe scripts/make_m5_checksums.py
    sha256sum -c docs/m5_checksums.sha256

Two groups, both checksummed. The first is versioned in this repository, so
the digest and the bytes travel together and either can check the other. The
second is deliberately not versioned -- the mash sketches and the full
cohort's 315 MB distance triangle -- and for those the digest is the ONLY
preserved record: it is what lets a regenerated file be checked against the
one the reported results came from, which is the whole reason to record a
digest for a file you are not keeping.

Standard sha256sum format, so `sha256sum -c` verifies it directly.
"""
import hashlib
import subprocess
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent

VERSIONED = [
    "results/tables/lineage_validation_full.txt",
    "results/tables/lineage_validation_pilot.txt",
    "results/tables/lineage_threshold_sensitivity_full.csv",
    "results/tables/lineage_threshold_sensitivity_pilot.csv",
    "data/processed/lineage_assignments_full.csv",
    "data/processed/lineage_assignments_pilot.csv",
    "data/interim/assembly_qc_full.csv",
    "data/interim/assembly_qc_pilot.csv",
    "data/interim/lineage/sketch_full/cluster_summary.json",
    "data/interim/lineage/sketch_full/evaluation_summary.json",
    "data/interim/lineage/sketch_full/mlst.tsv",
    "data/interim/lineage/sketch_full/run_parameters.tsv",
    "data/interim/lineage/sketch_pilot/cluster_summary.json",
    "data/interim/lineage/sketch_pilot/evaluation_summary.json",
    "data/interim/lineage/sketch_pilot/mlst.tsv",
    "data/interim/lineage/sketch_pilot/run_parameters.tsv",
    "data/interim/lineage/sketch_pilot/pair_table.csv",
    "data/interim/lineage/sketch_pilot/mash_triangle.txt",
]

NOT_VERSIONED = [
    "data/interim/lineage/sketch_full/mash_triangle.txt",
    "data/interim/lineage/sketch_full/sketches.msh",
    "data/interim/lineage/sketch_pilot/sketches.msh",
]

CONFIG = [
    "configs/lineage.yaml",
    "configs/amrfinder.yaml",
    "configs/lineage_versions.lock.json",
    "configs/cohort.yaml",
]

# Git already protects these; the digests are here so the manifest describes
# the whole milestone rather than only its data, and so a copy taken outside
# the repository can still be checked.
DOCS = [
    "docs/02_roadmap_v01_to_v02.md",
    "docs/03_m5_to_m6_handoff.md",
    "docs/04_m5_review.md",
    "scripts/verify_m5_consistency.py",
    "scripts/make_m5_checksums.py",
]


def digest(path: Path) -> tuple[str, int]:
    h = hashlib.sha256()
    size = 0
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            h.update(block)
            size += len(block)
    return h.hexdigest(), size


def section(title: str, paths: list[str], note: str) -> list[str]:
    lines = [f"# {title}", f"# {note}", "#"]
    missing = []
    for rel in paths:
        full = ROOT / rel
        if not full.exists():
            missing.append(rel)
            continue
        h, size = digest(full)
        lines.append(f"{h}  {rel}")
    for rel in missing:
        lines.append(f"# MISSING AT TIME OF WRITING: {rel}")
    # Not a blank line: sha256sum -c reports blank lines as improperly
    # formatted, and a manifest that prints warnings invites doubt about
    # whether it actually verified anything.
    lines.append("#")
    return lines


head = subprocess.run(["git", "rev-parse", "HEAD"], capture_output=True,
                      text=True, cwd=ROOT).stdout.strip()

out = [
    "# AMR-TRACE | M5 deliverable checksums (SHA-256)",
    "#",
    "# Verify with:  sha256sum -c docs/m5_checksums.sha256",
    "# Paths are relative to the repository root.",
    f"# Recorded at commit {head}",
    "#",
    "# Digests cover the completed M5 analysis. Nothing here was recomputed to",
    "# produce this file; the bytes are the ones the reported results came from.",
    "#",
]
out += section(
    "VERSIONED IN THIS REPOSITORY",
    VERSIONED,
    "Bytes and digest travel together, so either can check the other.")
out += section(
    "NOT VERSIONED -- DIGEST IS THE ONLY PRESERVED RECORD",
    NOT_VERSIONED,
    "Sketches and the full cohort's 315 MB triangle. Regenerable from the "
    "assemblies; check a regenerated copy against these.")
out += section(
    "CONFIGURATION THE ANALYSIS READ",
    CONFIG,
    "Registered criteria, pinned tools and the Stage 2 record.")
out += section(
    "MILESTONE RECORDS",
    DOCS,
    "Tracked by git; digested so a copy taken elsewhere can still be checked.")

(ROOT / "docs" / "m5_checksums.sha256").write_text(
    "\n".join(out), encoding="utf-8", newline="\n")
print(f"wrote docs/m5_checksums.sha256 at commit {head[:12]}")
print(f"  versioned    : {len(VERSIONED)}")
print(f"  not versioned: {len(NOT_VERSIONED)}")
print(f"  configuration: {len(CONFIG)}")
