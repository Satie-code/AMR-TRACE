"""Check that every M5 record agrees on the operating point and the verdicts.

Not a pipeline stage and not part of the analysis: a reviewer's tool. It reads
the finished artefacts and fails if any two of them disagree about the full
cohort's selected threshold, its structural figures, or the six registered
criterion verdicts.

Why it exists. Through this milestone the recurring defect was never a wrong
calculation -- it was a correct number stated in one place and a stale claim
about it in another: a pilot threshold in prose beside a cohort figure, "NOT
ONE of the 62 sequence types" above a computed 50 of 1064, a criterion whose
verdict fitted no bucket and vanished from the summary. Those are exactly the
disagreements a cross-check catches and a careful reading does not.

Exits 0 when everything agrees, 1 on any disagreement, 2 if a record is
missing. It recomputes nothing.

    .venv\\Scripts\\python.exe scripts/verify_m5_consistency.py
"""
from __future__ import annotations

import json
import re
import sys
from pathlib import Path

import yaml

PROJECT_ROOT = Path(__file__).resolve().parent.parent

AUDIT = PROJECT_ROOT / "results" / "tables" / "lineage_validation_full.txt"
SUMMARY = (PROJECT_ROOT / "data" / "interim" / "lineage" / "sketch_full"
           / "cluster_summary.json")
SWEEP = (PROJECT_ROOT / "results" / "tables"
         / "lineage_threshold_sensitivity_full.csv")
ASSIGNMENTS = PROJECT_ROOT / "data" / "processed" / "lineage_assignments_full.csv"
ROADMAP = PROJECT_ROOT / "docs" / "02_roadmap_v01_to_v02.md"
LINEAGE_CFG = PROJECT_ROOT / "configs" / "lineage.yaml"

CRITERIA_EXPECTED = {
    "C1_label_leakage": "pass",
    "C2_structure": "pass",
    "C3_reproducibility": "pass",
    "C4_biological_plausibility": "qualified",
    "C5_confounding": "pass",
    "C6_fragmentation_robustness": "pass",
}


def main() -> int:
    problems: list[str] = []
    notes: list[str] = []

    for path in (AUDIT, SUMMARY, SWEEP, ASSIGNMENTS, ROADMAP, LINEAGE_CFG):
        if not path.exists():
            print(f"MISSING: {path.relative_to(PROJECT_ROOT)}", file=sys.stderr)
            return 2

    summary = json.loads(SUMMARY.read_text(encoding="utf-8"))
    audit = AUDIT.read_text(encoding="utf-8")
    flat = " ".join(audit.split())
    roadmap = ROADMAP.read_text(encoding="utf-8")
    cfg = yaml.safe_load(LINEAGE_CFG.read_text(encoding="utf-8"))

    # ---- the operating point ---------------------------------------------
    threshold = float(summary["threshold"])
    linkage = str(summary["linkage"])
    notes.append(f"summary operating point       {linkage} @ {threshold:.6f}")

    found = re.search(r"distance threshold\s+([\d.]+)", audit)
    if not found:
        problems.append("audit does not state a distance threshold")
    elif abs(float(found.group(1)) - threshold) > 1e-9:
        problems.append(
            f"audit threshold {found.group(1)} != summary {threshold:.6f}")
    else:
        notes.append(f"audit provenance threshold    {found.group(1)}")

    if f"{threshold:.6f}" not in roadmap:
        problems.append(
            f"roadmap does not state the selected threshold {threshold:.6f}")
    else:
        notes.append(f"roadmap states                {threshold:.6f}")

    # The selected point must exist in the sweep that chose it.
    sweep_rows = SWEEP.read_text(encoding="utf-8").splitlines()
    header = sweep_rows[0].split(",")
    try:
        i_link, i_thr = header.index("linkage"), header.index("threshold")
    except ValueError:
        problems.append("sweep table lacks linkage/threshold columns")
        i_link = i_thr = None
    if i_link is not None:
        hit = [r for r in sweep_rows[1:]
               if r.split(",")[i_link] == linkage
               and abs(float(r.split(",")[i_thr]) - threshold) < 1e-9]
        if not hit:
            problems.append(
                f"the sweep contains no row for {linkage} @ {threshold:.6f}")
        else:
            notes.append(f"sweep contains the row        yes ({len(hit)})")

    # ---- structural figures ----------------------------------------------
    shape = summary["structure"]
    n_rows = sum(1 for _ in ASSIGNMENTS.open(encoding="utf-8")) - 1

    # The summary stores no isolate count, but it stores two counts with their
    # fractions, so the population can be derived twice independently. If those
    # two disagree with each other or with the file, one of them was computed
    # over a different population -- which is the failure this whole check is
    # looking for.
    derived = []
    for count_key, frac_key in (("largest", "largest_fraction"),
                                ("singletons", "singleton_fraction")):
        frac = float(shape[frac_key])
        if frac > 0:
            derived.append(round(int(shape[count_key]) / frac))
    if len(set(derived)) > 1:
        problems.append(
            f"the summary's own fractions imply different populations: "
            f"{derived}")
    elif derived and derived[0] != n_rows:
        problems.append(
            f"assignments hold {n_rows:,} rows, the summary's fractions imply "
            f"{derived[0]:,}")
    else:
        notes.append(f"assignment rows               {n_rows:,} "
                     f"(matches both derived counts)")

    audit_pop = re.search(r"Population:\s*([\d,]+) isolates", audit)
    if audit_pop and int(audit_pop.group(1).replace(",", "")) != n_rows:
        problems.append(
            f"audit reports a population of {audit_pop.group(1)} against "
            f"{n_rows:,} assignment rows")
    elif audit_pop:
        notes.append(f"audit population              {audit_pop.group(1)}")

    for label, key, pattern in (
        ("clusters", "n_clusters", r"clusters\s+(\d[\d,]*)"),
        ("singletons", "singletons", r"singletons\s+(\d[\d,]*)"),
    ):
        want = int(shape[key])
        if f"{want:,}" not in flat and str(want) not in flat:
            problems.append(f"audit never states {label} = {want}")
        else:
            notes.append(f"audit states {label:<16} {want:,}")

    # ---- the six verdicts -------------------------------------------------
    registered = cfg["gate"]["pilot_must_pass"]
    if sorted(registered) != sorted(CRITERIA_EXPECTED):
        problems.append(
            "the registered criteria in configs/lineage.yaml are not the six "
            "this check knows about; the gate may have been edited")
    for name, expected_start in CRITERIA_EXPECTED.items():
        found = re.search(rf"{re.escape(name)}\s+(\S+)", audit)
        if not found:
            problems.append(f"audit carries no verdict for {name}")
            continue
        verdict = found.group(1)
        if not verdict.startswith(expected_start):
            problems.append(
                f"{name}: audit says '{verdict}', expected '{expected_start}...'")
        else:
            notes.append(f"{name:<32} {verdict}")

    # Every criterion must also appear in the roadmap's cohort entry.
    cohort_entry = roadmap[roadmap.index("### M5 outcome (2026-12-14)"):] \
        if "### M5 outcome (2026-12-14)" in roadmap else ""
    if not cohort_entry:
        problems.append("roadmap has no 2026-12-14 cohort entry")
    else:
        for short in ("C1", "C2", "C3", "C4", "C5", "C6"):
            if short not in cohort_entry:
                problems.append(f"roadmap cohort entry omits {short}")
        if "qualified" not in cohort_entry:
            problems.append("roadmap does not record C4 as qualified")
        if "not demonstrated" not in cohort_entry:
            problems.append("roadmap does not record C6 as not demonstrated")

    # ---- report -----------------------------------------------------------
    print("AMR-TRACE | M5 cross-record consistency")
    print("=" * 72)
    for note in notes:
        print(f"  ok    {note}")
    if problems:
        print()
        print(f"  {len(problems)} DISAGREEMENT(S):")
        for problem in problems:
            print(f"    - {problem}")
        return 1
    print()
    print("  All records agree on the operating point, the structural figures")
    print("  and the six registered verdicts.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
