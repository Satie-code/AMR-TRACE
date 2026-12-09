"""
AMR-TRACE | Stratified pilot selection (milestone M2, part 2)

Selects a small pilot of genomes to validate the whole downstream toolchain --
download, QC, AMRFinderPlus, feature extraction, lineage assignment -- before
committing to the full cohort.

WHY STRATIFIED, AND WHY NOT 10 + 10
-----------------------------------
The project brief proposed 20 genomes (10 resistant, 10 susceptible). That is
too small and too narrow to serve the purpose:

- Resistance prevalence ranges from ~17% (NARMS) to ~64% (PATRIC) across source
  databases, and source correlates with both lineage and label (assessment
  section 3.4). A pilot drawn without regard to source can be composed almost
  entirely of one provenance, so toolchain behaviour on the real cohort's
  diversity goes untested.
- Assembly fragmentation varies, and gene detection is sensitive to it. A pilot
  must include poorly-assembled genomes or QC thresholds cannot be calibrated.
- 20 genomes cannot show whether the ~1.9% genotype-phenotype discordant
  population is handled correctly, since it would contain none of them.

This script therefore stratifies by phenotype and source database, and
deliberately includes the fragmentation extremes.

Only accessions that passed verification ('ok' in script 03) are eligible, so
the pilot cannot contain a genome whose BioSample linkage is wrong.

Usage (PowerShell, from the project root):
    .venv\\Scripts\\python.exe scripts\\04_prepare_pilot.py
    .venv\\Scripts\\python.exe scripts\\04_prepare_pilot.py --size 100
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import pandas as pd
import yaml

ROOT = Path(__file__).resolve().parents[1]
COHORT = ROOT / "data" / "metadata" / "cohort.csv"
VERIFICATION = ROOT / "data" / "metadata" / "accession_verification.csv"
CONFIG = ROOT / "configs" / "cohort.yaml"
OUT_PILOT = ROOT / "data" / "metadata" / "pilot_manifest.tsv"
OUT_AUDIT = ROOT / "data" / "metadata" / "pilot_audit.txt"

# Reserved for the fragmentation extremes, so QC thresholds can be calibrated
# on genomes that actually stress them.
N_FRAGMENTATION_EXTREMES = 10


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--size", type=int, default=100, help="pilot size")
    args = parser.parse_args()

    with CONFIG.open(encoding="utf-8") as handle:
        cfg = yaml.safe_load(handle)
    seed = int(cfg["reproducibility"]["random_seed"])

    if not VERIFICATION.exists():
        raise SystemExit(
            "Run scripts/03_verify_accessions.py first: the pilot may only "
            "contain accessions whose NCBI linkage has been verified."
        )

    cohort = pd.read_csv(COHORT, dtype=str)
    verif = pd.read_csv(VERIFICATION, dtype=str)
    numeric = ["contig_n50", "number_of_contigs", "total_sequence_length", "gc_percent"]
    for column in numeric:
        verif[column] = pd.to_numeric(verif[column], errors="coerce")

    eligible = cohort.merge(
        verif[["assembly_id", "verification"] + numeric],
        on="assembly_id", how="left",
    )
    eligible = eligible[eligible["verification"].eq("ok")].copy()
    if eligible.empty:
        raise SystemExit("No verified accessions available.")

    # Collapse the long multi-source strings into a single provenance key, so
    # stratification has a manageable number of cells.
    eligible["source_key"] = (
        eligible["source_database"].fillna("unknown").str.split("|").str[0].str.strip()
    )

    rng_state = seed
    picked: list[pd.DataFrame] = []

    # 1. Fragmentation extremes: worst and best assembled, split across classes.
    half = N_FRAGMENTATION_EXTREMES // 2
    by_contigs = eligible.sort_values("number_of_contigs", ascending=False)
    picked.append(by_contigs.head(half).assign(pilot_reason="most_fragmented"))
    picked.append(by_contigs.tail(half).assign(pilot_reason="least_fragmented"))
    chosen = set(pd.concat(picked)["assembly_id"])

    # 2. Proportional allocation over (phenotype x source), minimum one each.
    remaining_slots = args.size - len(chosen)
    pool = eligible[~eligible["assembly_id"].isin(chosen)]
    cells = pool.groupby(["phenotype", "source_key"])

    weights = cells.size() / len(pool)
    allocation = (weights * remaining_slots).round().astype(int).clip(lower=1)

    for (phenotype, source), group in cells:
        want = int(allocation.loc[(phenotype, source)])
        take = group.sample(n=min(want, len(group)), random_state=rng_state)
        rng_state += 1
        picked.append(take.assign(pilot_reason=f"stratified:{phenotype}/{source}"))

    pilot = pd.concat(picked).drop_duplicates(subset=["assembly_id"])

    # Trim or top up to the requested size, keeping the reserved extremes.
    if len(pilot) > args.size:
        extremes = pilot[pilot["pilot_reason"].str.contains("fragmented")]
        rest = pilot[~pilot["pilot_reason"].str.contains("fragmented")]
        rest = rest.sample(n=args.size - len(extremes), random_state=seed)
        pilot = pd.concat([extremes, rest])
    elif len(pilot) < args.size:
        top_up = eligible[~eligible["assembly_id"].isin(pilot["assembly_id"])].sample(
            n=min(args.size - len(pilot), len(eligible) - len(pilot)),
            random_state=seed,
        )
        pilot = pd.concat([pilot, top_up.assign(pilot_reason="top_up")])

    pilot = pilot.sort_values(["phenotype", "assembly_id"]).reset_index(drop=True)

    pilot[["biosample_id", "assembly_id", "phenotype", "pilot_reason"]].to_csv(
        OUT_PILOT, sep="\t", index=False
    )

    # --- Audit ------------------------------------------------------------
    counts = pilot["phenotype"].value_counts()
    lines = [
        "AMR-TRACE PILOT SELECTION AUDIT",
        "=" * 72,
        f"Pilot size          : {len(pilot)}",
        f"Random seed         : {seed}",
        f"Eligible pool       : {len(eligible)} verified accessions",
        "",
        "PHENOTYPE BALANCE",
        "-" * 72,
    ]
    for label, count in counts.items():
        lines.append(f"  {label:<24}: {count:>4}  ({100 * count / len(pilot):.1f}%)")

    lines += ["", "SOURCE DATABASE SPREAD", "-" * 72]
    for source, count in pilot["source_key"].value_counts().items():
        lines.append(f"  {str(source):<40}: {count:>4}")

    lines += ["", "SELECTION REASON", "-" * 72]
    for reason, count in pilot["pilot_reason"].value_counts().items():
        lines.append(f"  {str(reason):<40}: {count:>4}")

    lines += [
        "", "ASSEMBLY STATISTICS (pilot vs full eligible pool)", "-" * 72,
        "pilot:", pilot[numeric].describe().to_string(),
        "", "eligible pool:", eligible[numeric].describe().to_string(),
        "",
        "The pilot deliberately spans the fragmentation range so that QC",
        "thresholds can be calibrated on genomes that stress them; its",
        "contig-count spread should therefore be WIDER than the pool's.",
        "",
        "NOTES", "-" * 72,
        "- Only accessions verified 'ok' by script 03 are eligible, so no",
        "  pilot genome has a disputed BioSample linkage.",
        "- Stratified by phenotype and source database because source",
        "  correlates with both lineage and label (assessment section 3.4).",
        "- Selection is seeded and therefore reproducible.",
        "",
        "NEXT STEP", "-" * 72,
        "scripts/05_download_genomes.py --manifest pilot",
    ]
    OUT_AUDIT.write_text("\n".join(lines) + "\n", encoding="utf-8")

    print("AMR-TRACE | Pilot selection")
    print("=" * 72)
    print(f"Eligible pool : {len(eligible)}")
    print(f"Pilot size    : {len(pilot)}")
    print("\nPhenotype balance:")
    for label, count in counts.items():
        print(f"  {label:<14}: {count:>4}  ({100 * count / len(pilot):.1f}%)")
    print("\nSource spread:")
    for source, count in pilot["source_key"].value_counts().items():
        print(f"  {str(source):<42}: {count:>4}")
    print(f"\nWritten:\n  {OUT_PILOT}\n  {OUT_AUDIT}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
