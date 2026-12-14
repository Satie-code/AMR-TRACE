"""
AMR-TRACE | M5: cluster the pilot into lineages and test criteria C2-C6

Takes the mash distances from scripts/13_lineage_evaluate.py, clusters them
across a sweep of linkages and thresholds, and reports every criterion fixed
in configs/lineage.yaml before any of this ran.

HOW THE OPERATING THRESHOLD IS CHOSEN
-------------------------------------
Not by eye, and not by a number quoted from another study. MLST sequence types
are an independent, externally defined partition of the same genomes, derived
from seven housekeeping loci rather than from whole-genome k-mers. The
threshold that maximises agreement with ST is therefore the one that best
recovers population structure that was defined without reference to our
distances at all. The sweep is reported in full either way, because the
roadmap is explicit that no universal cutoff exists and a single number would
misrepresent that.

WHY AVERAGE LINKAGE IS THE DEFAULT, AND WHY SINGLE LINKAGE IS STILL REPORTED
----------------------------------------------------------------------------
Single linkage joins clusters on their closest pair, so one intermediate
genome can merge two unrelated groups -- the "one giant cluster" failure the
roadmap names. Average linkage resists that. Rather than assert this, the
sweep runs all three linkages and the audit shows what each does, so the
choice is visible as a measurement.

Usage (PowerShell, from the project root):
    .venv\\Scripts\\python.exe scripts\\14_lineage_cluster.py --manifest pilot
"""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import yaml
from scipy.cluster.hierarchy import fcluster, linkage
from scipy.stats import fisher_exact
from sklearn.metrics import adjusted_mutual_info_score, adjusted_rand_score

PROJECT_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(PROJECT_ROOT / "scripts"))

from lineage_io import (
    load_sibling_script,
    mantel_haenszel,
    odds_ratio_ci,
    subset_condensed,  # noqa: E402
    read_triangle,
    reorder_condensed,
    resolve_population,
    registered_criteria,
    satisfies_structure,
    supplementary_criteria,
)
CONFIG_PATH = PROJECT_ROOT / "configs" / "lineage.yaml"
AMR_CONFIG = PROJECT_ROOT / "configs" / "amrfinder.yaml"

LINKAGES = ("single", "average", "complete")

MANIFESTS = {
    "pilot": PROJECT_ROOT / "data" / "metadata" / "pilot_manifest.tsv",
    "full": PROJECT_ROOT / "data" / "metadata" / "assembly_manifest.tsv",
}


def cluster_at(condensed: np.ndarray, method: str, threshold: float) -> np.ndarray:
    """Cut a hierarchy of the condensed distances at `threshold`.

    Takes the condensed vector rather than a square matrix: squareform on
    8,172 genomes would allocate 0.53 GB to hold what the 0.27 GB condensed
    form already says, and linkage only wants the condensed form anyway.
    """
    tree = linkage(condensed, method=method)
    return fcluster(tree, t=threshold, criterion="distance")



def fragmentation_test(is_singleton, n_contigs) -> tuple[float, float]:
    """Are the most fragmented assemblies disproportionately singletons?

    C6 asks whether the partition is tracking assembly quality rather than
    ancestry. A singleton that exists only because its assembly is shattered
    into many contigs is an artefact, not a lineage.

    Used for both the selected operating point and the sensitivity analysis, so
    that the two numbers are produced by identical logic rather than by two
    copies of it that can drift apart.
    """
    is_singleton = np.asarray(is_singleton, dtype=bool)
    n_contigs = pd.Series(np.asarray(n_contigs)).astype(float)
    worst_quartile = (n_contigs >= n_contigs.quantile(0.75)).to_numpy()
    table = [
        [int((worst_quartile & is_singleton).sum()),
         int((worst_quartile & ~is_singleton).sum())],
        [int((~worst_quartile & is_singleton).sum()),
         int((~worst_quartile & ~is_singleton).sum())],
    ]
    odds, p_value = fisher_exact(table)
    return float(odds), float(p_value)


def describe(labels: np.ndarray) -> dict:
    sizes = pd.Series(labels).value_counts()
    return {
        "n_clusters": int(len(sizes)),
        "largest": int(sizes.iloc[0]),
        "largest_fraction": float(sizes.iloc[0] / len(labels)),
        "singletons": int((sizes == 1).sum()),
        "clusters_ge_5": int((sizes >= 5).sum()),
        "singleton_fraction": float((sizes == 1).sum() / len(labels)),
        "fraction_in_clusters_of_5_plus": float(
            sizes[sizes >= 5].sum() / len(labels)),
    }


def wilson(successes: int, total: int, z: float = 1.959963985) -> tuple[float, float]:
    if total == 0:
        return (float("nan"), float("nan"))
    p = successes / total
    denom = 1 + z**2 / total
    centre = (p + z**2 / (2 * total)) / denom
    half = z * np.sqrt(p * (1 - p) / total + z**2 / (4 * total**2)) / denom
    return (max(0.0, centre - half), min(1.0, centre + half))



def _sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def _verify_determinism(assignments: Path, sketch_dir: Path,
                        manifest: str, labels: str) -> dict:
    """Re-run this script in a fresh interpreter and compare byte for byte.

    The registered C3 criterion is "byte-identical cluster assignments across
    two independent runs", so it needs a second process, not a second function
    call. The child gets a different PYTHONHASHSEED: if any label depended on
    string hash order it would differ here, which is the failure an in-process
    check cannot see.

    The reference is MOVED ASIDE first. If the child fails to write, the
    comparison must not silently succeed against the file already on disk --
    that false pass happened earlier in this work and is the reason for the
    move rather than a copy.
    """
    reference_sha = _sha256(assignments)
    stash = assignments.with_suffix(assignments.suffix + ".determinism_ref")
    summary_path = sketch_dir / "cluster_summary.json"
    summary_stash = summary_path.with_suffix(".json.determinism_ref")

    if stash.exists():
        stash.unlink()
    assignments.rename(stash)
    if summary_path.exists():
        if summary_stash.exists():
            summary_stash.unlink()
        summary_path.rename(summary_stash)

    env = dict(os.environ)
    env["PYTHONHASHSEED"] = "12345" if env.get("PYTHONHASHSEED") != "12345" else "999"
    result = {
        "checked": True,
        "method": (
            "re-ran scripts/14_lineage_cluster.py in a separate interpreter "
            "with a different PYTHONHASHSEED; the reference file was moved "
            "aside first so a stale output cannot produce a false pass"
        ),
        "child_hash_seed": env["PYTHONHASHSEED"],
        "reference_sha256": reference_sha,
    }
    try:
        completed = subprocess.run(
            # --labels must be passed through. Without it the child falls
            # back to the default source, which on a cohort run does not
            # exist, so C3 would fail on a missing file and be reported as
            # assignments that do not reproduce. The two runs have to differ
            # in hash seed alone.
            [sys.executable, str(Path(__file__).resolve()),
             "--manifest", manifest, "--labels", labels],
            cwd=str(PROJECT_ROOT), env=env,
            capture_output=True, text=True, timeout=7200,
        )
        result["child_returncode"] = completed.returncode
        if completed.returncode != 0:
            result["identical"] = False
            result["error"] = (
                "the re-run failed, so determinism is NOT demonstrated: "
                + (completed.stderr or "").strip()[-800:]
            )
        elif not assignments.exists():
            result["identical"] = False
            result["error"] = "the re-run wrote no assignments file"
        else:
            rerun_sha = _sha256(assignments)
            result["rerun_sha256"] = rerun_sha
            result["identical"] = (rerun_sha == reference_sha)
            if not result["identical"]:
                result["error"] = (
                    "the two runs disagree, so the assignments are not "
                    "reproducible from the same inputs"
                )
    except subprocess.TimeoutExpired:
        result["identical"] = False
        result["error"] = "the re-run exceeded the 2 hour timeout"
    finally:
        if not assignments.exists():
            stash.rename(assignments)
        else:
            stash.unlink()
        if not summary_path.exists() and summary_stash.exists():
            summary_stash.rename(summary_path)
        elif summary_stash.exists():
            summary_stash.unlink()
    return result


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--manifest", default="pilot")
    # Mirrors script 13's flag, including its default. Our own AMRFinderPlus
    # run covers the pilot only, so a cohort run must say "portal" explicitly
    # rather than have a default quietly decide where its labels came from.
    parser.add_argument("--labels", choices=("ours", "portal"), default="ours",
                        help="source of the tetracycline-determinant labels "
                             "recorded in the assignments table: our "
                             "AMRFinder run (pilot only) or the AMR Portal's "
                             "annotation (whole cohort)")
    parser.add_argument("--verify-determinism", action="store_true",
                        help="re-run in a fresh interpreter under a "
                             "different hash seed and compare the "
                             "assignments byte for byte, which is what "
                             "C3 registers")
    parser.add_argument("--min-threshold", type=float, default=0.0005)
    parser.add_argument("--max-threshold", type=float, default=0.030)
    parser.add_argument("--steps", type=int, default=60)
    parser.add_argument("--sensitivity-threshold", type=float, default=None,
                        help="also cluster at this fixed threshold and report "
                             "it as a labelled sensitivity analysis; it never "
                             "overrides the selected operating point")
    parser.add_argument("--sensitivity-linkage", default="average",
                        help="linkage for --sensitivity-threshold")
    args = parser.parse_args()

    with CONFIG_PATH.open(encoding="utf-8") as handle:
        cfg = yaml.safe_load(handle)
    with AMR_CONFIG.open(encoding="utf-8") as handle:
        amr_cfg = yaml.safe_load(handle)

    sketch_dir = PROJECT_ROOT / "data" / "interim" / "lineage" / f"sketch_{args.manifest}"
    triangle_path = sketch_dir / "mash_triangle.txt"
    if not triangle_path.exists():
        print(f"ERROR: {triangle_path} is missing. "
              f"Run scripts/13_lineage_evaluate.py first.", file=sys.stderr)
        return 2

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

    names, raw_condensed = read_triangle(triangle_path)
    # mash sketches in the order it was given, so this is normally a no-op --
    # but it is done explicitly, because a divergence would mispair every
    # distance and nothing downstream would reveal it.
    condensed = reorder_condensed(raw_condensed, names, accessions)

    mlst_raw = pd.read_csv(
        sketch_dir / "mlst.tsv", sep="\t", header=None, dtype=str,
        names=["file", "scheme", "st"] + [f"locus{i}" for i in range(1, 9)],
    )
    mlst_raw["assembly_id"] = (
        mlst_raw["file"].str.split("/").str[-1].str.replace(".fna.gz", "", regex=False)
    )
    st = mlst_raw.set_index("assembly_id")["st"].reindex(accessions)

    cohort = pd.read_csv(
        PROJECT_ROOT / "data" / "metadata" / "cohort.csv", dtype=str
    ).set_index("assembly_id")
    source = cohort["source_database"].reindex(accessions).fillna("unknown")
    qc = pd.read_csv(
        PROJECT_ROOT / amr_cfg["outputs"]["qc_table"].format(
            manifest=args.manifest)).set_index("assembly_id")
    contigs = qc["n_contigs_measured"].reindex(accessions)

    # Determinant labels for the assignments table's carrier column. No
    # criterion in this script consumes it -- C1, the criterion that tests
    # determinants, is computed in script 13 -- but it is written to a file
    # that others will read, so where it came from is recorded rather than
    # inferred from which manifest was run.
    subclass = str(amr_cfg["features"]["tetracycline_subclass"]).upper()
    if args.labels == "portal":
        portal_path = PROJECT_ROOT / amr_cfg["outputs"]["portal_genotype"].format(
            manifest=args.manifest)
        portal_provenance = PROJECT_ROOT / amr_cfg["outputs"][
            "portal_provenance"].format(manifest=args.manifest)
        # Script 11's gate, loaded rather than reimplemented, as script 13
        # does it: the same cache must not be trusted here on weaker terms.
        baseline = load_sibling_script("11_rule_baseline.py")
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
        hits_path = PROJECT_ROOT / amr_cfg["outputs"][
            "features_long"].format(manifest=args.manifest)
        if not hits_path.exists():
            print(f"ERROR: {hits_path.name} does not exist.", file=sys.stderr)
            print("  Our own AMRFinderPlus run covers the pilot only. For a "
                  "cohort run pass --labels portal, or annotate the cohort "
                  "first (M6).", file=sys.stderr)
            return 2
        hits = pd.read_csv(hits_path)
        label_source = "our own AMRFinderPlus run"

    carriers = set(hits[
        (hits["element_type"] == "AMR") & (hits["element_subtype"] == "AMR")
        & (hits["drug_subclass"].astype(str).str.upper() == subclass)
        & (hits["assembly_id"].isin(accessions))
    ]["assembly_id"])

    # A False in the carrier column means "the label source reported no such
    # determinant", which is NOT the same as the gene being absent: an isolate
    # the source never annotated is also False. The schema is left alone to
    # keep the pilot's assignments checksum valid, so the distinction is
    # recorded here instead of encoded there.
    annotated_ids = set(hits["assembly_id"]) & set(accessions)
    unannotated = [a for a in accessions if a not in annotated_ids]
    print(f"Labels     : {label_source}")
    print(f"Carriers   : {len(carriers)}/{len(accessions)} carry a {subclass} "
          f"determinant ({len(annotated_ids)} of {len(accessions)} annotated)")
    if unannotated:
        print(f"             {len(unannotated)} isolates were never annotated "
              f"by this source; their False is not evidence of absence")

    print("AMR-TRACE | M5 clustering and criteria C2-C6")
    print("=" * 72)
    print(f"Isolates   : {len(accessions)}")
    print(f"STs        : {st.nunique()} distinct (Achtman scheme)")

    # ---- the sweep --------------------------------------------------------
    thresholds = np.linspace(args.min_threshold, args.max_threshold, args.steps)
    rows = []
    for method in LINKAGES:
        tree = linkage(condensed, method=method)
        for threshold in thresholds:
            labels = fcluster(tree, t=threshold, criterion="distance")
            shape = describe(labels)
            rows.append({
                "linkage": method,
                "threshold": round(float(threshold), 6),
                **shape,
                "ami_vs_st": adjusted_mutual_info_score(st.astype(str), labels),
                "ari_vs_st": adjusted_rand_score(st.astype(str), labels),
                "ami_vs_source": adjusted_mutual_info_score(source.astype(str), labels),
                "ami_vs_phenotype": adjusted_mutual_info_score(truth.astype(str), labels),
            })
    sweep = pd.DataFrame(rows)

    # ---- the operating point ---------------------------------------------
    # Among settings that satisfy C2's structural requirements, take the one
    # agreeing best with MLST. Both parts matter: agreement alone would happily
    # pick a setting that puts almost every genome in its own cluster.
    # The operating point is selected under the REGISTERED criterion, at every
    # scale. Selecting it under the supplementary thresholds would let a
    # post-pilot addition choose the parameters, which is overriding the
    # registered criterion by the back door.
    structural = registered_criteria(cfg)
    supplementary = supplementary_criteria(cfg)
    print(f"\nC2 registered thresholds (govern selection): {structural}")
    if supplementary:
        print(f"C2-S supplementary thresholds (reported only): {supplementary}")
    keep = sweep.apply(
        lambda row: satisfies_structure(row.to_dict(), structural), axis=1)
    usable = sweep[keep]
    if usable.empty:
        print("\nNo setting satisfies C2. The sweep is written out; nothing is chosen.",
              file=sys.stderr)
        sweep.to_csv(
            PROJECT_ROOT / cfg["outputs"]["threshold_sensitivity"].format(
                manifest=args.manifest),
            index=False, lineterminator="\n")
        return 1

    best = usable.loc[usable["ami_vs_st"].idxmax()]
    method, threshold = best["linkage"], float(best["threshold"])
    labels = cluster_at(condensed, method, threshold)
    chosen = describe(labels)

    # What the supplementary thresholds WOULD have selected, computed so the
    # two can be compared, and deliberately not used.
    supplementary_point = None
    if supplementary:
        keep_s = sweep.apply(
            lambda row: satisfies_structure(row.to_dict(), supplementary), axis=1)
        usable_s = sweep[keep_s]
        if usable_s.empty:
            supplementary_point = {"satisfiable": False}
        else:
            best_s = usable_s.loc[usable_s["ami_vs_st"].idxmax()]
            supplementary_point = {
                "satisfiable": True,
                "n_settings": int(len(usable_s)),
                "linkage": str(best_s["linkage"]),
                "threshold": round(float(best_s["threshold"]), 6),
                "n_clusters": int(best_s["n_clusters"]),
                "largest_fraction": float(best_s["largest_fraction"]),
                "singleton_fraction": float(best_s["singleton_fraction"]),
                "fraction_in_clusters_of_5_plus": float(
                    best_s["fraction_in_clusters_of_5_plus"]),
                "ami_vs_st": float(best_s["ami_vs_st"]),
                "same_as_registered": bool(
                    str(best_s["linkage"]) == str(method)
                    and abs(float(best_s["threshold"]) - threshold) < 1e-9),
            }
        print(f"\nC2-S would have selected: "
              + ("no setting satisfies it" if not supplementary_point["satisfiable"]
                 else f"{supplementary_point['linkage']} at "
                      f"{supplementary_point['threshold']:.6f} "
                      f"(same as registered: "
                      f"{supplementary_point['same_as_registered']})"))

    print(f"\nOperating point: {method} linkage at mash distance {threshold:.6f}")
    print(f"  chosen as the best MLST agreement among the "
          f"{len(usable)} of {len(sweep)} settings that satisfy C2")
    print(f"  clusters {chosen['n_clusters']}, largest {chosen['largest']} "
          f"({chosen['largest_fraction']:.1%}), singletons {chosen['singletons']}")
    print(f"  AMI vs ST {best['ami_vs_st']:.4f}, ARI vs ST {best['ari_vs_st']:.4f}")

    assignments = pd.DataFrame({
        "assembly_id": accessions,
        "lineage": [f"L{v:03d}" for v in labels],
        "sequence_type": st.to_numpy(),
        "phenotype": truth.reindex(accessions).to_numpy(),
        "source_database": source.to_numpy(),
        "n_contigs": contigs.to_numpy(),
        "carries_target_determinant": [a in carriers for a in accessions],
    })

    # ---- C3, part one: determinism of the clustering call itself ----------
    # Two calls in THIS process on the SAME in-memory distance array. This is
    # a necessary condition, not the registered criterion: it cannot detect a
    # different matrix being read from disk, label numbering that depends on
    # iteration order, or sensitivity to PYTHONHASHSEED. The registered
    # criterion -- byte-identical assignments across two INDEPENDENT runs --
    # is checked by --verify-determinism, which re-runs this script in a fresh
    # interpreter under a different hash seed.
    again = cluster_at(condensed, method, threshold)
    deterministic_in_process = bool(np.array_equal(labels, again))
    reproducible = deterministic_in_process  # kept for the summary's old key

    # ---- sensitivity analysis at a fixed threshold ------------------------
    # Computed AFTER the operating point is fixed, so it cannot influence the
    # selection. Written to its own file and reported in its own section.
    #
    # C1 is deliberately not restated here: it compares pairwise distances
    # against determinant labels and never sees a cluster, so it is identical
    # under both settings. Reporting it twice would invent a difference.
    sensitivity = None
    if args.sensitivity_threshold is not None:
        s_method = args.sensitivity_linkage
        s_threshold = float(args.sensitivity_threshold)
        s_labels = cluster_at(condensed, s_method, s_threshold)
        s_shape = describe(s_labels)
        s_series = pd.Series(s_labels)
        s_singleton = s_series.map(s_series.value_counts()).eq(1).to_numpy()
        s_odds, s_p = fragmentation_test(s_singleton, contigs.to_numpy())
        sensitivity = {
            "label": "sensitivity analysis, NOT the selected operating point",
            "linkage": s_method,
            "threshold": round(s_threshold, 6),
            "provenance": (
                "the threshold the selection procedure returned on the "
                "95-isolate pilot, carried here unchanged to show how the "
                "partition moves with cohort size"
            ),
            "structure": s_shape,
            "ami_vs_st": float(adjusted_mutual_info_score(st.astype(str), s_labels)),
            "ari_vs_st": float(adjusted_rand_score(st.astype(str), s_labels)),
            "ami_vs_source": float(
                adjusted_mutual_info_score(source.astype(str), s_labels)),
            "ami_vs_phenotype": float(
                adjusted_mutual_info_score(truth.astype(str), s_labels)),
            "satisfies_registered_c2": bool(
                satisfies_structure(s_shape, structural)),
            "satisfies_supplementary": (
                bool(satisfies_structure(s_shape, supplementary))
                if supplementary else None),
            "fragmentation_singleton_odds_ratio": s_odds,
            "fragmentation_singleton_p": s_p,
            "same_as_selected": bool(
                s_method == method and abs(s_threshold - threshold) < 1e-9),
            "c1_identical_by_construction": True,
        }
        out_sens = Path(str(PROJECT_ROOT / cfg["outputs"]["assignments"].format(
            manifest=args.manifest)).replace(".csv", "_sensitivity.csv"))
        pd.DataFrame({
            "assembly_id": accessions,
            "lineage": [f"S{int(c):04d}" for c in s_labels],
            "sequence_type": st.to_numpy(),
            "phenotype": truth.reindex(accessions).to_numpy(),
        }).to_csv(out_sens, index=False, lineterminator="\n")
        sensitivity["written_to"] = out_sens.name
        print(f"\nSENSITIVITY ANALYSIS ({s_method} @ {s_threshold:.6f}) -- "
              f"not the selected point:")
        print(f"  {s_shape['n_clusters']} clusters, "
              f"{s_shape['singleton_fraction']:.1%} singletons, "
              f"largest {s_shape['largest_fraction']:.1%}, "
              f"AMI vs ST {sensitivity['ami_vs_st']:.4f}")
        print(f"  registered C2: "
              f"{'satisfied' if sensitivity['satisfies_registered_c2'] else 'NOT satisfied'}"
              f"  |  same as selected: {sensitivity['same_as_selected']}")

    # ---- C5 confounding ---------------------------------------------------
    ami_source = adjusted_mutual_info_score(source.astype(str), labels)
    ami_phenotype = adjusted_mutual_info_score(truth.astype(str), labels)

    prevalence = (
        assignments.groupby("lineage")
        .agg(n=("assembly_id", "size"),
             resistant=("phenotype", lambda s: int((s == "resistant").sum())))
    )
    prevalence["prevalence"] = prevalence["resistant"] / prevalence["n"]
    prevalence[["ci_low", "ci_high"]] = [
        wilson(int(r), int(n)) for r, n in zip(prevalence["resistant"], prevalence["n"])
    ]

    # ---- C6 fragmentation -------------------------------------------------
    sizes = assignments["lineage"].value_counts()
    singleton_ids = set(sizes[sizes == 1].index)
    is_singleton = assignments["lineage"].isin(singleton_ids)
    median_contigs_singleton = float(assignments.loc[is_singleton, "n_contigs"].median()) \
        if is_singleton.any() else float("nan")
    median_contigs_clustered = float(assignments.loc[~is_singleton, "n_contigs"].median()) \
        if (~is_singleton).any() else float("nan")
    frag_odds, frag_p = fragmentation_test(
        is_singleton.to_numpy(), assignments["n_contigs"].to_numpy())

    # ---- C6 in depth ------------------------------------------------------
    # The registered test is unchanged; this reports the evidence around it.
    contig_values = assignments["n_contigs"].astype(float).to_numpy()
    singleton_mask = is_singleton.to_numpy()
    worst = contig_values >= np.quantile(contig_values, 0.75)
    primary_table = [
        [int((worst & singleton_mask).sum()), int((worst & ~singleton_mask).sum())],
        [int((~worst & singleton_mask).sum()), int((~worst & ~singleton_mask).sum())],
    ]
    c6_primary = odds_ratio_ci(primary_table)

    def _quartiles(values):
        if values.size == 0:
            return None
        return {
            "n": int(values.size),
            "median": float(np.median(values)),
            "q1": float(np.quantile(values, 0.25)),
            "q3": float(np.quantile(values, 0.75)),
            "p90": float(np.quantile(values, 0.90)),
            "max": float(values.max()),
        }

    # Sensitivity to the QC exclusion threshold, by tightening only.
    qc_sweep = []
    registered_cut = 500
    for cut in (registered_cut, 450, 400, 350, 300, 250):
        keep_idx = np.flatnonzero(contig_values <= cut)
        if keep_idx.size < 50:
            qc_sweep.append({"max_contigs": cut, "n": int(keep_idx.size),
                             "note": "too few isolates left to cluster"})
            continue
        sub = subset_condensed(condensed, len(accessions), keep_idx)
        sub_labels = cluster_at(sub, method, threshold)
        sub_series = pd.Series(sub_labels)
        sub_singleton = sub_series.map(sub_series.value_counts()).eq(1).to_numpy()
        sub_contigs = contig_values[keep_idx]
        sub_worst = sub_contigs >= np.quantile(sub_contigs, 0.75)
        entry = odds_ratio_ci([
            [int((sub_worst & sub_singleton).sum()),
             int((sub_worst & ~sub_singleton).sum())],
            [int((~sub_worst & sub_singleton).sum()),
             int((~sub_worst & ~sub_singleton).sum())],
        ])
        entry["max_contigs"] = cut
        entry["n_clusters"] = int(sub_series.nunique())
        entry["singleton_fraction"] = float(sub_singleton.mean())
        entry["is_registered_cut"] = bool(cut == registered_cut)
        qc_sweep.append(entry)

    # Conditioned on population structure: Mantel-Haenszel over sequence types.
    st_values = st.astype(str).to_numpy()
    typed = (st_values != "-") & (st_values != "nan") & (st_values != "")
    strata, n_iso_in_strata = [], 0
    for value in pd.unique(st_values[typed]):
        rows = st_values == value
        if rows.sum() < 2:
            continue
        w, s = worst[rows], singleton_mask[rows]
        strata.append([
            [int((w & s).sum()), int((w & ~s).sum())],
            [int((~w & s).sum()), int((~w & ~s).sum())],
        ])
        n_iso_in_strata += int(rows.sum())
    c6_structure = mantel_haenszel(strata) if strata else {
        "note": "no sequence type carries two or more isolates"}
    c6_structure["n_isolates_in_strata"] = n_iso_in_strata
    c6_structure["n_strata_offered"] = len(strata)
    c6_structure["untyped_excluded"] = int((~typed).sum())

    c6_analysis = {
        "registered_test_unchanged": (
            "top contig quartile against singleton status, Fisher's exact; the "
            "statistic and its p-value are the same numbers as before"
        ),
        "primary": c6_primary,
        "contigs_singleton": _quartiles(contig_values[singleton_mask]),
        "contigs_clustered": _quartiles(contig_values[~singleton_mask]),
        "qc_threshold_sensitivity": qc_sweep,
        "qc_sweep_direction": (
            "tightening only: the distance matrix holds QC-passing isolates "
            "alone, because scripts/13 sketches the population "
            "resolve_population returns, so relaxing past the registered 500 "
            "contigs would require re-sketching genomes that were never "
            "sketched"
        ),
        "structure_stratified": c6_structure,
    }

    out_assignments = PROJECT_ROOT / cfg["outputs"]["assignments"].format(
        manifest=args.manifest)
    out_sweep = PROJECT_ROOT / cfg["outputs"]["threshold_sensitivity"].format(
        manifest=args.manifest)
    for path in (out_assignments, out_sweep):
        path.parent.mkdir(parents=True, exist_ok=True)
    assignments.sort_values(["lineage", "assembly_id"]).to_csv(
        out_assignments, index=False, lineterminator="\n")
    sweep.to_csv(out_sweep, index=False, lineterminator="\n")

    summary = {
        "manifest": args.manifest,
        # The invocation that produced this summary, so the audit can print
        # what was RUN instead of reconstructing a plausible command from the
        # manifest name. The reconstruction omitted every flag of this script
        # and would not have reproduced the run: without --labels portal a
        # cohort re-run fails on an annotation file that covers the pilot only.
        "command": "scripts/14_lineage_cluster.py " + " ".join(sys.argv[1:]),
        # Where the carrier column's labels came from, and how many isolates
        # the source never annotated. Recorded because a False in that column
        # cannot distinguish "no determinant" from "never annotated", and the
        # brief forbids reading a missing annotation as proof of absence.
        "determinant_labels": {
            "source": label_source,
            "flag": args.labels,
            "annotated": len(annotated_ids),
            "unannotated": len(unannotated),
            "carriers": len(carriers),
            "caveat": (
                "False in carries_target_determinant means this source "
                "reported no such determinant, which includes isolates it "
                "never annotated; it is not evidence of gene absence"
            ),
        },
        "linkage": method,
        "threshold": threshold,
        "selection_rule": (
            "highest adjusted mutual information with MLST sequence type among "
            "settings satisfying C2's structural requirements"
        ),
        "structure": chosen,
        "ami_vs_st": float(best["ami_vs_st"]),
        "ari_vs_st": float(best["ari_vs_st"]),
        "ami_vs_source": float(ami_source),
        "ami_vs_phenotype": float(ami_phenotype),
        "deterministic_in_process": deterministic_in_process,
        "cross_process_determinism": None,  # filled in by --verify-determinism
        "c2_registered_thresholds": structural,
        "c2_registered_settings_satisfying": int(len(usable)),
        "c2_supplementary_thresholds": supplementary,
        "c2_supplementary_operating_point": supplementary_point,
        "sensitivity_analysis": sensitivity,
        "c6_analysis": c6_analysis,
        "fragmentation_singleton_odds_ratio": float(frag_odds),
        "fragmentation_singleton_p": float(frag_p),
        "median_contigs_singleton": median_contigs_singleton,
        "median_contigs_clustered": median_contigs_clustered,
    }
    (sketch_dir / "cluster_summary.json").write_text(
        json.dumps(summary, indent=2, sort_keys=True) + "\n",
        encoding="utf-8", newline="\n")

    if args.verify_determinism:
        summary["cross_process_determinism"] = _verify_determinism(
            out_assignments, sketch_dir, args.manifest, args.labels)
        (sketch_dir / "cluster_summary.json").write_text(
            json.dumps(summary, indent=2, sort_keys=True) + "\n",
            encoding="utf-8", newline="\n")

    print(f"\nC3 in-process      : "
          f"{'identical' if deterministic_in_process else 'FAILED'}")
    cpd = summary.get("cross_process_determinism")
    if cpd is None:
        print("C3 cross-process   : not run (pass --verify-determinism)")
    else:
        print(f"C3 cross-process   : "
              f"{'byte-identical' if cpd['identical'] else 'FAILED'} "
              f"({cpd['reference_sha256'][:16]})")
    print(f"C5 AMI vs source   : {ami_source:.4f}")
    print(f"C5 AMI vs phenotype: {ami_phenotype:.4f}")
    ci = c6_primary
    if ci["ci_low"] is not None:
        print(f"C6 interval        : OR {ci['odds_ratio']:.2f} "
              f"95% CI [{ci['ci_low']:.2f}, {ci['ci_high']:.2f}] "
              f"p={ci['p_value']:.4f} n={ci['n']:,}")
    mh = c6_analysis["structure_stratified"]
    if mh.get("odds_ratio") is not None:
        print(f"C6 by sequence type: MH OR {mh['odds_ratio']:.2f} "
              f"over {mh['n_strata_used']} strata "
              f"({mh['n_isolates_in_strata']:,} isolates)")
    print(f"C6 fragmentation   : singleton odds ratio {frag_odds:.2f} (p={frag_p:.3f}); "
          f"median contigs {median_contigs_singleton:.0f} singleton vs "
          f"{median_contigs_clustered:.0f} clustered")
    print(f"\nWritten:\n  {out_assignments}\n  {out_sweep}\n"
          f"  {sketch_dir / 'cluster_summary.json'}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
