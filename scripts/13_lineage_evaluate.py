"""
AMR-TRACE | M5: evaluate candidate lineage-clustering methods (criterion C1-C2)

Runs mash and mlst over a manifest, then tests the criterion that decides the
method: does the distance measure encode the phenotype?

WHY C1 HAS VETO POWER
---------------------
A lineage-aware split exists to measure generalisation to unseen population
structure. Mash distance is a whole-genome k-mer distance, so it counts
accessory content -- plasmids included. The tetracycline determinants this
project predicts are largely plasmid- and transposon-borne, so two isolates
that share a resistance plasmid can be pulled together BY THE RESISTANCE
ITSELF. Cluster on that and the "held-out lineage" partly encodes the held-out
label, which would make the M7 result meaningless in a way no downstream
check would catch.

THE CONTROL THAT MAKES THE TEST INFORMATIVE
-------------------------------------------
Resistant isolates really can be phylogenetically clustered -- that is the Yu
et al. 2025 effect this project is about -- so finding that tet-sharing pairs
are closer proves nothing on its own: it is exactly what true lineage
structure predicts. The informative comparison is WITHIN a sequence type.
Among pairs of the same ST, ancestry is held approximately constant, so any
remaining association between distance and shared tetracycline genes is
accessory content rather than shared descent. That is the leak.

Usage (PowerShell, from the project root):
    .venv\\Scripts\\python.exe scripts\\13_lineage_evaluate.py --manifest pilot
"""

from __future__ import annotations

import argparse
import json
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np
import pandas as pd
import yaml
from scipy import stats

PROJECT_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(PROJECT_ROOT / "scripts"))

from wsl_bridge import WslError, check_distribution, to_wsl_path  # noqa: E402
from lineage_io import (  # noqa: E402
    iter_pair_blocks,
    pair_group_distances,
    read_triangle,
    resolve_population,
)

CONFIG_PATH = PROJECT_ROOT / "configs" / "lineage.yaml"
AMR_CONFIG = PROJECT_ROOT / "configs" / "amrfinder.yaml"
SKETCH_SCRIPT = PROJECT_ROOT / "scripts" / "wsl" / "13_lineage_sketch.sh"
GENOME_DIR = PROJECT_ROOT / "data" / "raw" / "genomes"

MANIFESTS = {
    "pilot": PROJECT_ROOT / "data" / "metadata" / "pilot_manifest.tsv",
    "full": PROJECT_ROOT / "data" / "metadata" / "assembly_manifest.tsv",
}


def run_sketch(
    accessions: list[str], out_dir: Path, sketch_size: int, kmer: int,
    env_prefix: str, threads: int, scheme: str,
    mlst_jobs: int = 4, mlst_chunk: int = 100,
) -> None:
    """Sketch, measure distances and type, in one crossing into WSL."""
    missing = [a for a in accessions if not (GENOME_DIR / f"{a}.fna.gz").exists()]
    if missing:
        raise SystemExit(
            f"ERROR: {len(missing)} genome file(s) are missing, e.g. {missing[:3]}.\n"
            "Run the M2 download first."
        )

    with tempfile.NamedTemporaryFile(
        "w", suffix=".tsv", delete=False, newline="\n", encoding="utf-8"
    ) as handle:
        for accession in accessions:
            handle.write(f"{accession}\t{to_wsl_path(GENOME_DIR / f'{accession}.fna.gz')}\n")
        list_path = Path(handle.name)

    try:
        command = [
            "wsl", "-e", "bash", to_wsl_path(SKETCH_SCRIPT),
            "--env-prefix", env_prefix,
            "--genome-list", to_wsl_path(list_path),
            "--out-dir", to_wsl_path(out_dir),
            "--sketch-size", str(sketch_size),
            "--kmer", str(kmer),
            "--threads", str(threads),
            "--scheme", scheme,
            # mlst walks its inputs serially, so concurrency has to come from
            # running several invocations over chunks of the list.
            "--mlst-jobs", str(mlst_jobs),
            "--mlst-chunk", str(mlst_chunk),
        ]
        result = subprocess.run(command, check=False)
        if result.returncode != 0:
            raise SystemExit(f"ERROR: the WSL sketch script exited {result.returncode}")
    finally:
        list_path.unlink(missing_ok=True)



def _load_script(filename: str):
    """Import a digit-prefixed sibling script.

    `import 11_rule_baseline` is not valid Python, but reimplementing that
    script's portal-cache verification here would leave two copies of a
    provenance gate to drift apart. Loading it is the lesser evil.
    """
    import importlib.util

    path = Path(__file__).resolve().parent / filename
    spec = importlib.util.spec_from_file_location(
        "amrtrace_" + filename.replace(".py", ""), path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def read_distances(path: Path, accessions: set[str]) -> tuple[list[str], np.ndarray]:
    """Load mash's lower triangle as (names, condensed distances).

    Returns scipy's condensed form rather than a pair table. At 8,172 genomes a
    DataFrame of the 33,386,706 pairs is about 2.4 GB, and the ordered-pair
    text `mash dist` would have written is 11 GB; the condensed vector is
    0.27 GB and is what linkage consumes anyway.
    """
    names, condensed = read_triangle(path)
    unknown = set(names) - accessions
    if unknown:
        raise SystemExit(
            f"ERROR: mash reported genomes not in the manifest: {sorted(unknown)[:5]}"
        )
    missing = accessions - set(names)
    if missing:
        raise SystemExit(
            f"ERROR: {len(missing)} manifest genome(s) absent from the distance "
            f"file, e.g. {sorted(missing)[:5]}. Clustering a subset silently "
            f"would change every lineage, so this is refused."
        )
    return names, condensed


def read_mlst(path: Path) -> pd.DataFrame:
    """Parse mlst's tab output: file, scheme, ST, then locus columns."""
    rows = []
    for line in path.read_text(encoding="utf-8").splitlines():
        if not line.strip():
            continue
        fields = line.split("\t")
        accession = fields[0].split("/")[-1].replace(".fna.gz", "")
        rows.append({
            "assembly_id": accession,
            "scheme": fields[1] if len(fields) > 1 else "",
            "sequence_type": fields[2] if len(fields) > 2 else "",
            "loci": ";".join(fields[3:]) if len(fields) > 3 else "",
        })
    return pd.DataFrame(rows)


def leakage_test(
    sharing: np.ndarray, apart: np.ndarray, label: str
) -> dict:
    """Mann-Whitney U comparing distances of sharing against non-sharing pairs.

    Takes the two distance arrays directly rather than a pair table, so the
    caller can stream them out of the condensed vector a row at a time.
    """
    if len(sharing) < 3 or len(apart) < 3:
        return {
            "label": label, "n_sharing": len(sharing), "n_apart": len(apart),
            "testable": False,
        }
    result = stats.mannwhitneyu(sharing, apart, alternative="two-sided")
    # Common-language effect size: P(a sharing pair is closer than a random
    # non-sharing pair). 0.5 means no association; it is the rank-biserial
    # statistic rescaled, and it is reported because a p-value over 4,465
    # pairs says almost nothing about magnitude.
    probability_closer = 1.0 - result.statistic / (len(sharing) * len(apart))
    return {
        "label": label,
        "n_sharing": int(len(sharing)),
        "n_apart": int(len(apart)),
        "testable": True,
        "median_sharing": float(np.median(sharing)),
        "median_apart": float(np.median(apart)),
        "u_statistic": float(result.statistic),
        "p_value": float(result.pvalue),
        "probability_sharing_pair_is_closer": float(probability_closer),
    }


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--manifest", choices=sorted(MANIFESTS), default="pilot")
    parser.add_argument("--labels", choices=("ours", "portal"), default="ours",
                        help="source of the tetracycline-determinant labels "
                             "for C1: our AMRFinder run (pilot only) or the "
                             "AMR Portal's annotation (whole cohort)")
    parser.add_argument("--max-pair-table", type=int, default=5_000_000,
                        help="write pair_table.csv only below this many pairs")
    parser.add_argument("--sketch-size", type=int, default=10000)
    parser.add_argument("--kmer", type=int, default=21)
    parser.add_argument("--threads", type=int, default=4)
    parser.add_argument("--mlst-jobs", type=int, default=4,
                        help="concurrent mlst invocations")
    parser.add_argument("--mlst-chunk", type=int, default=100,
                        help="genomes per mlst invocation")
    # ecoli_achtman_4, not ecoli: see scripts/wsl/12_setup_lineage.sh. "ecoli"
    # is the Pasteur scheme, which typed 66 of 100 pilot genomes under labels
    # the literature does not use; Achtman typed 99 and returned ST131, ST11,
    # ST167, ST69 and ST1193 -- the recognised AMR-associated lineages.
    parser.add_argument("--scheme", default="ecoli_achtman_4")
    parser.add_argument("--reuse", action="store_true",
                        help="reuse existing sketch output instead of recomputing")
    args = parser.parse_args()

    with CONFIG_PATH.open(encoding="utf-8") as handle:
        cfg = yaml.safe_load(handle)
    with AMR_CONFIG.open(encoding="utf-8") as handle:
        amr_cfg = yaml.safe_load(handle)

    lock_path = PROJECT_ROOT / cfg["outputs"]["version_lock"]
    if not lock_path.exists():
        print(f"ERROR: {lock_path.name} is missing. Run scripts/12_setup_lineage.py.",
              file=sys.stderr)
        return 2
    lock = json.loads(lock_path.read_text(encoding="utf-8"))
    env_prefix = lock["environment"]["prefix"]

    # Lineages must be defined on the same population the baseline is scored
    # on, or the M7 split will not line up with it. That population is
    # "manifest order, restricted to qc_pass", which is exactly what script
    # 09's feature matrix contains -- derived here from QC directly, because
    # the feature matrix needs AMRFinderPlus to have annotated every assembly
    # and the full cohort's annotation is a separate ~21-hour job.
    population, attrition = resolve_population(
        MANIFESTS[args.manifest],
        PROJECT_ROOT / amr_cfg["outputs"]["qc_table"].format(
            manifest=args.manifest),
        bool(amr_cfg["qc"]["exclude_failures"]),
        verification_path=(
            PROJECT_ROOT / "data" / "metadata" / "accession_verification.csv"),
    )
    accessions = population["assembly_id"].tolist()
    truth = population.set_index("assembly_id")["phenotype"]
    print(f"Population : {attrition['evaluated']:,} of {attrition['manifest']:,} "
          f"manifest isolates "
          f"({attrition['qc_failures']} failed QC, "
          f"{attrition['absent_from_qc']} not measured)")

    out_dir = PROJECT_ROOT / "data" / "interim" / "lineage" / f"sketch_{args.manifest}"
    out_dir.mkdir(parents=True, exist_ok=True)

    print("AMR-TRACE | M5 method evaluation")
    print("=" * 72)
    print(f"Manifest   : {args.manifest} ({len(accessions)} isolates)")
    print(f"mash       : {lock['tools']['mash']['observed']}  "
          f"(s={args.sketch_size}, k={args.kmer})")
    print(f"mlst       : {lock['tools']['mlst']['observed']}  scheme={args.scheme}")

    distances_path = out_dir / "mash_triangle.txt"
    if args.reuse and distances_path.exists():
        print("\nReusing existing sketch output (--reuse)")
    else:
        try:
            check_distribution()
        except WslError as error:
            print(f"ERROR: {error}", file=sys.stderr)
            return 2
        print()
        run_sketch(accessions, out_dir, args.sketch_size, args.kmer,
                   env_prefix, args.threads, args.scheme,
                   args.mlst_jobs, args.mlst_chunk)

    names, condensed = read_distances(distances_path, set(accessions))
    # Every pair index below is relative to the distance file's own genome
    # order, so that order is what the per-isolate arrays are built against.
    order = names
    n_genomes = len(order)
    n_pairs = int(condensed.size)
    mlst = read_mlst(out_dir / "mlst.tsv").set_index("assembly_id")
    print(f"\nPairs      : {n_pairs:,} unordered")
    print(f"Distances  : min {condensed.min():.6f}, "
          f"median {np.median(condensed):.6f}, "
          f"max {condensed.max():.6f}")

    typed = mlst["sequence_type"].reindex(order)
    resolved = typed[~typed.isin(["", "-"]) & typed.notna()]
    print(f"MLST       : {len(resolved)}/{len(accessions)} typed, "
          f"{resolved.nunique()} distinct ST(s)")
    print(f"             most common: "
          f"{', '.join(f'ST{s} x{n}' for s, n in resolved.value_counts().head(5).items())}")

    # ---- which isolates carry a target-subclass determinant ----------------
    # Two possible label sources, and the choice is not cosmetic.
    #
    # "ours" is our own AMRFinderPlus run, which is what the pilot used and
    # what M4's baseline was scored against. It covers the pilot only.
    #
    # "portal" is the AMR Portal's own annotation of the same assemblies,
    # which covers the whole cohort. Using it means the full-cohort C1 result
    # rests on a DIFFERENT label source than the pilot's, so the two are not
    # strictly the same test repeated at scale. M4 measured how far the two
    # sources agree on the pilot (median Jaccard 0.83 for AMR elements, with
    # ours finding more), so this is a known and quantified difference rather
    # than an unexamined substitution. The alternative -- running AMRFinder
    # over 8,172 assemblies, roughly 21 hours -- belongs to M6.
    subclass = str(amr_cfg["features"]["tetracycline_subclass"]).upper()
    if args.labels == "portal":
        portal_path = PROJECT_ROOT / amr_cfg["outputs"]["portal_genotype"].format(
            manifest=args.manifest)
        portal_provenance = PROJECT_ROOT / amr_cfg["outputs"][
            "portal_provenance"].format(manifest=args.manifest)
        # The same verification gate script 11 applies, loaded rather than
        # reimplemented: a second copy of a provenance check is a second thing
        # to drift.
        baseline = _load_script("11_rule_baseline.py")
        with (PROJECT_ROOT / "configs" / "cohort.yaml").open(encoding="utf-8") as handle:
            cohort_cfg = yaml.safe_load(handle)
        refusals = baseline.verify_portal_cache(
            portal_path, portal_provenance, cohort_cfg, args.manifest)
        if refusals:
            print("ERROR: the portal cache cannot be trusted as a label source:",
                  file=sys.stderr)
            for reason in refusals:
                print(f"  - {reason}", file=sys.stderr)
            print("  Re-run scripts/10_compare_portal.py --manifest "
                  f"{args.manifest} --fetch-only", file=sys.stderr)
            return 2
        hits = pd.read_csv(portal_path, dtype={"element_symbol": str})
        label_source = f"AMR Portal cache ({portal_path.name})"
    else:
        hits = pd.read_csv(PROJECT_ROOT / amr_cfg["outputs"][
            "features_long"].format(manifest=args.manifest))
        label_source = "our own AMRFinderPlus run"

    carriers = set(
        hits[
            (hits["element_type"] == "AMR")
            & (hits["element_subtype"] == "AMR")
            & (hits["drug_subclass"].astype(str).str.upper() == subclass)
            & (hits["assembly_id"].isin(accessions))
        ]["assembly_id"]
    )
    annotated = int(hits["assembly_id"].nunique())
    print(f"Labels     : {label_source}")
    print(f"Carriers   : {len(carriers)}/{len(accessions)} carry a {subclass} "
          f"determinant ({annotated} assemblies annotated)")

    # Per-isolate arrays in the distance file's order. The pair properties are
    # then derived inside the block walk instead of being stored per pair.
    carrier = np.array([a in carriers for a in order], dtype=bool)
    # Untyped isolates get a distinct negative code each, so they never count
    # as sharing a sequence type with anything -- including each other.
    # pd.factorize, not hash(): Python randomises string hashing per process
    # unless PYTHONHASHSEED is fixed, so hashed codes would make the within-ST
    # comparison non-reproducible between runs, and collisions would silently
    # merge two sequence types. factorize is deterministic and collision-free.
    st_series = pd.Series(typed.to_numpy())
    resolved_values = set(resolved.unique())
    codes = pd.factorize(st_series.where(st_series.isin(resolved_values)))[0]
    st_codes = codes.astype(np.int64)
    # factorize marks the untyped -1. Give each its own negative code so that
    # two untyped isolates never count as sharing a sequence type.
    untyped = st_codes < 0
    st_codes[untyped] = -1 - np.arange(int(untyped.sum()))

    # ---- C1 ---------------------------------------------------------------
    overall = leakage_test(
        *pair_group_distances(condensed, n_genomes, carrier), "all pairs")
    within = leakage_test(
        *pair_group_distances(condensed, n_genomes, carrier, restrict_same=st_codes),
        "pairs within the same ST")

    # Which sequence types actually supply the within-ST comparison. Reported
    # because a result driven by one lineage is not the same finding as one
    # drawn from many, and only this script holds the pair data to tell.
    contributions = []
    for code in sorted(set(st_codes[st_codes >= 0].tolist())):
        members = np.flatnonzero(st_codes == code)
        if members.size < 2:
            continue
        sub = pair_group_distances(
            condensed, n_genomes, carrier,
            restrict_same=np.where(st_codes == code, code, -1 - np.arange(n_genomes)),
        )
        total = sub[0].size + sub[1].size
        if not total:
            continue
        contributions.append({
            "sequence_type": str(st_series.iloc[int(members[0])]),
            "n_isolates": int(members.size),
            "n_pairs": int(total),
            "n_sharing_pairs": int(sub[0].size),
        })
    contributions.sort(key=lambda row: row["n_pairs"], reverse=True)
    within_composition = {
        "n_sequence_types_contributing": len(contributions),
        "top": contributions[:5],
        "largest_share_of_pairs": (
            contributions[0]["n_pairs"] / sum(c["n_pairs"] for c in contributions)
            if contributions else None
        ),
    }

    print("\nC1  LABEL LEAKAGE")
    print("-" * 72)
    for result in (overall, within):
        if not result["testable"]:
            print(f"  {result['label']}: not testable "
                  f"({result['n_sharing']} sharing, {result['n_apart']} other)")
            continue
        print(f"  {result['label']}  "
              f"({result['n_sharing']:,} sharing vs {result['n_apart']:,} other)")
        print(f"    median distance  : {result['median_sharing']:.6f} sharing, "
              f"{result['median_apart']:.6f} other")
        print(f"    P(sharing closer): "
              f"{result['probability_sharing_pair_is_closer']:.4f}")
        print(f"    Mann-Whitney p   : {result['p_value']:.3e}")

    # The per-pair table is written only while it is small enough to be worth
    # having. At 8,172 genomes it is 33,386,706 rows and about 2.4 GB of CSV
    # that nothing downstream reads -- the condensed triangle it derives from
    # is already on disk and is two orders of magnitude smaller.
    out_pairs = out_dir / "pair_table.csv"
    if n_pairs <= args.max_pair_table:
        blocks = []
        for i, partners, distances in iter_pair_blocks(condensed, n_genomes):
            blocks.append(pd.DataFrame({
                "reference": order[i],
                "query": [order[j] for j in partners],
                "distance": distances,
                "shares_target_gene": carrier[i] & carrier[partners],
                "same_st": st_codes[partners] == st_codes[i],
            }))
        pd.concat(blocks, ignore_index=True).to_csv(
            out_pairs, index=False, lineterminator="\n")
    else:
        print(f"\n  pair table not written: {n_pairs:,} pairs is above "
              f"--max-pair-table {args.max_pair_table:,}; the condensed "
              f"triangle in mash_triangle.txt holds the same distances")
        out_pairs = None
    summary = {
        "manifest": args.manifest,
        # See the note in script 14: what was run, not what was guessed.
        "command": "scripts/13_lineage_evaluate.py " + " ".join(sys.argv[1:]),
        "sketch_size": args.sketch_size,
        "kmer": args.kmer,
        "scheme": args.scheme,
        "n_isolates": len(accessions),
        "n_pairs": int(n_pairs),
        "n_typed": int(len(resolved)),
        "n_distinct_st": int(resolved.nunique()),
        "c1_all_pairs": overall,
        "c1_within_st": within,
        "label_source": label_source,
        "n_carriers": int(len(carriers)),
        "c1_within_st_composition": within_composition,
        "mash_version": lock["tools"]["mash"]["observed"],
        "mlst_version": lock["tools"]["mlst"]["observed"],
    }
    (out_dir / "evaluation_summary.json").write_text(
        json.dumps(summary, indent=2, sort_keys=True) + "\n", encoding="utf-8", newline="\n"
    )
    print(f"\nWritten:\n  {out_pairs}\n  {out_dir / 'evaluation_summary.json'}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
