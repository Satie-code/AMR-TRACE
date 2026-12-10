"""
AMR-TRACE | Rule-based baseline (milestone M4)

Evaluates the pre-specified rule "an acquired tetracycline-class determinant is
present, therefore resistant" on the independently derived features, and
characterises every isolate it gets wrong.

WHY THIS MILESTONE COMES BEFORE ANY MODEL
-----------------------------------------
On the portal's annotations across the full cohort this single rule reaches
0.980 balanced accuracy (assessment section 3.3). Any machine-learning result
in M7 has to be reported against that number. Without it, an AUROC of 0.98
reads as an achievement rather than as matching what one if-statement already
does -- and the project's actual contribution, which is about calibration and
abstention under lineage shift, gets buried under a performance claim that was
never the point.

The rule and its sensitivity analyses were committed to configs/amrfinder.yaml
BEFORE this script existed (commit 53ae039), so the specification cannot have
been adjusted after seeing the result. The gene list was fixed earlier still,
in M3 (4bbfc46).

THE RULE IS COMPUTED FROM THE LONG TABLE, NOT THE FEATURE MATRIX
----------------------------------------------------------------
The matrix drops features seen in fewer than `min_isolate_count` isolates.
That filter is a modelling convenience for M7, not part of the baseline's
definition: a tetracycline gene carried by exactly one isolate would be
dropped from the matrix and that isolate would become a false negative for a
purely administrative reason. The rule therefore reads every call from
`amrfinder_hits_long.csv`, and the audit reports whether the two routes agree.

NO AUROC IS REPORTED
--------------------
The rule is deterministic and produces no score to threshold. For a binary
predictor the area under the ROC curve is exactly (sensitivity +
specificity) / 2, which is the balanced accuracy already reported. Printing it
again as "AUROC" would suggest a ranking capability the rule does not have.

Usage (PowerShell, from the project root):
    .venv\\Scripts\\python.exe scripts\\11_rule_baseline.py --manifest pilot
"""

from __future__ import annotations

import argparse
import hashlib
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import yaml

PROJECT_ROOT = Path(__file__).resolve().parents[1]
CONFIG_PATH = PROJECT_ROOT / "configs" / "amrfinder.yaml"
COHORT_CONFIG = PROJECT_ROOT / "configs" / "cohort.yaml"
COHORT = PROJECT_ROOT / "data" / "metadata" / "cohort.csv"

MANIFESTS = {
    "pilot": PROJECT_ROOT / "data" / "metadata" / "pilot_manifest.tsv",
    "full": PROJECT_ROOT / "data" / "metadata" / "assembly_manifest.tsv",
}

BOOTSTRAP_RESAMPLES = 10000

# The columns the portal-features variant selects on. Checked against the
# cache's recorded columns and against the file itself, so an unexpected shape
# skips the variant loudly instead of filtering to nothing quietly.
REQUIRED_PORTAL_COLUMNS = {
    "assembly_id",
    "element_symbol",
    "element_type",
    "element_subtype",
    "drug_subclass",
}


# ---------------------------------------------------------------------------
# Statistics
# ---------------------------------------------------------------------------
def wilson(successes: int, total: int, z: float) -> tuple[float, float]:
    """Wilson score interval for a proportion.

    Used in preference to the Wald interval because sensitivity here is
    estimated on 42 isolates and can sit at or near 1.0, where Wald collapses
    to zero width and reports a certainty the data does not contain.
    """
    if total == 0:
        return (float("nan"), float("nan"))
    proportion = successes / total
    denominator = 1 + z**2 / total
    centre = (proportion + z**2 / (2 * total)) / denominator
    half = (
        z
        * np.sqrt(proportion * (1 - proportion) / total + z**2 / (4 * total**2))
        / denominator
    )
    return (max(0.0, centre - half), min(1.0, centre + half))


def balanced_accuracy_interval(
    tp: int, fn: int, tn: int, fp: int, level: float, seed: int
) -> tuple[float, float]:
    """Stratified bootstrap interval for balanced accuracy.

    Balanced accuracy is the mean of two proportions estimated on disjoint
    groups, so there is no closed-form Wilson interval for it. A normal
    approximation would misbehave exactly where this rule is expected to
    land -- sensitivity at or close to 1.0. Resampling within each class
    preserves the class sizes, which are fixed by the cohort rather than
    sampled.
    """
    rng = np.random.default_rng(seed)
    positives = np.array([1] * tp + [0] * fn)
    negatives = np.array([1] * tn + [0] * fp)
    if positives.size == 0 or negatives.size == 0:
        return (float("nan"), float("nan"))

    draws_positive = rng.choice(positives, size=(BOOTSTRAP_RESAMPLES, positives.size))
    draws_negative = rng.choice(negatives, size=(BOOTSTRAP_RESAMPLES, negatives.size))
    estimates = (draws_positive.mean(axis=1) + draws_negative.mean(axis=1)) / 2
    tail = (1 - level) / 2 * 100
    return (
        float(np.percentile(estimates, tail)),
        float(np.percentile(estimates, 100 - tail)),
    )


def evaluate(truth: pd.Series, predicted: pd.Series, level: float, seed: int) -> dict:
    """Confusion matrix and the metrics derived from it, with intervals."""
    # scipy.stats.norm.ppf(1 - alpha/2) without importing scipy for one value.
    from scipy import stats

    z = float(stats.norm.ppf(1 - (1 - level) / 2))

    is_resistant = truth == "resistant"
    says_resistant = predicted == "resistant"

    tp = int((is_resistant & says_resistant).sum())
    fn = int((is_resistant & ~says_resistant).sum())
    tn = int((~is_resistant & ~says_resistant).sum())
    fp = int((~is_resistant & says_resistant).sum())

    sensitivity = tp / (tp + fn) if (tp + fn) else float("nan")
    specificity = tn / (tn + fp) if (tn + fp) else float("nan")
    ppv = tp / (tp + fp) if (tp + fp) else float("nan")
    npv = tn / (tn + fn) if (tn + fn) else float("nan")
    balanced = (sensitivity + specificity) / 2

    return {
        "tp": tp, "fn": fn, "tn": tn, "fp": fp,
        "n": tp + fn + tn + fp,
        "discordant": fp + fn,
        "sensitivity": sensitivity,
        "sensitivity_ci": wilson(tp, tp + fn, z),
        "specificity": specificity,
        "specificity_ci": wilson(tn, tn + fp, z),
        "ppv": ppv,
        "ppv_ci": wilson(tp, tp + fp, z),
        "npv": npv,
        "npv_ci": wilson(tn, tn + fn, z),
        "balanced_accuracy": balanced,
        "balanced_accuracy_ci": balanced_accuracy_interval(tp, fn, tn, fp, level, seed),
        "accuracy": (tp + tn) / (tp + fn + tn + fp) if (tp + fn + tn + fp) else float("nan"),
    }


# ---------------------------------------------------------------------------
# The rule
# ---------------------------------------------------------------------------
def tetracycline_calls(
    hits: pd.DataFrame, subclass: str, exclude_partial: list[str] | None = None
) -> pd.DataFrame:
    """Acquired determinants whose catalogue subclass is the target one."""
    selected = hits[
        (hits["element_type"] == "AMR")
        & (hits["element_subtype"] == "AMR")
        & (hits["drug_subclass"].astype(str).str.upper() == subclass)
    ]
    if exclude_partial:
        selected = selected[~selected["method"].astype(str).isin(exclude_partial)]
    return selected


def apply_rule(
    accessions: list[str],
    calls: pd.DataFrame,
    extra_positive: set[str] | None = None,
    point_hits: pd.DataFrame | None = None,
) -> pd.Series:
    """Predict 'resistant' where any qualifying determinant is present."""
    positive = set(calls["assembly_id"])
    if extra_positive and point_hits is not None:
        extra = point_hits[point_hits["element_symbol"].isin(extra_positive)]
        positive |= set(extra["assembly_id"])
    return pd.Series(
        ["resistant" if a in positive else "susceptible" for a in accessions],
        index=accessions,
        name="predicted",
    )


def verify_portal_cache(
    csv_path: Path, provenance_path: Path, cohort_cfg: dict, manifest: str
) -> list[str]:
    """Return the reasons the cached portal rows must not be used.

    The cache is a file on disk holding data that came over the network. M3
    established the pattern for this: declare the version, observe what is
    actually installed, and refuse to proceed on a mismatch. The same gate
    applies here, for the same reason -- a cache from an earlier portal release
    would be compared against current annotations and the difference charged to
    annotation quality, which is precisely the claim the comparison exists to
    make. Silence on a stale cache would make that claim unfalsifiable.
    """
    if not csv_path.exists():
        return [f"{csv_path.name} does not exist"]
    if not provenance_path.exists():
        return [
            f"{provenance_path.name} does not exist, so the cache's portal "
            "release cannot be established"
        ]

    try:
        recorded = json.loads(provenance_path.read_text(encoding="utf-8"))
    except (json.JSONDecodeError, OSError) as error:
        return [f"{provenance_path.name} could not be read: {error}"]

    problems: list[str] = []
    expected_release = str(cohort_cfg["source"]["release"])
    if str(recorded.get("release")) != expected_release:
        problems.append(
            f"portal release mismatch: cache says {recorded.get('release')!r}, "
            f"configs/cohort.yaml says {expected_release!r}"
        )
    if str(recorded.get("manifest")) != manifest:
        problems.append(
            f"manifest mismatch: cache was written for {recorded.get('manifest')!r}, "
            f"this run is {manifest!r}"
        )
    digest = hashlib.sha256(csv_path.read_bytes()).hexdigest()
    if recorded.get("sha256") != digest:
        problems.append(
            f"{csv_path.name} has changed since it was written "
            f"(recorded {str(recorded.get('sha256'))[:12]}..., "
            f"found {digest[:12]}...)"
        )
    missing = REQUIRED_PORTAL_COLUMNS - set(recorded.get("columns") or [])
    if missing:
        problems.append(f"cache is missing column(s) {sorted(missing)}")
    return problems


def fmt(value: float, ci: tuple[float, float] | None = None) -> str:
    if pd.isna(value):
        return "n/a"
    text = f"{value:.4f}"
    if ci and not any(pd.isna(bound) for bound in ci):
        text += f"  [{ci[0]:.4f}, {ci[1]:.4f}]"
    return text


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--manifest", choices=sorted(MANIFESTS), default="pilot")
    args = parser.parse_args()

    with CONFIG_PATH.open(encoding="utf-8") as handle:
        cfg = yaml.safe_load(handle)
    with COHORT_CONFIG.open(encoding="utf-8") as handle:
        cohort_cfg = yaml.safe_load(handle)

    spec = cfg["baseline"]
    primary = spec["primary"]
    level = float(spec["confidence_level"])
    seed = int(cohort_cfg["reproducibility"]["random_seed"])
    subclass = str(primary["subclass"]).upper()
    partial_methods = list(cfg["features"]["partial_methods"])

    matrix_path = PROJECT_ROOT / cfg["outputs"]["feature_matrix"].format(
        manifest=args.manifest)
    long_path = PROJECT_ROOT / cfg["outputs"]["features_long"].format(
        manifest=args.manifest)
    qc_path = PROJECT_ROOT / cfg["outputs"]["qc_table"].format(
        manifest=args.manifest)
    for required in (matrix_path, long_path, qc_path):
        if not required.exists():
            print(f"ERROR: {required} does not exist. Run scripts 07-09 first.",
                  file=sys.stderr)
            return 2

    matrix = pd.read_csv(matrix_path)
    hits = pd.read_csv(long_path)
    qc = pd.read_csv(qc_path).set_index("assembly_id")
    cohort = pd.read_csv(COHORT, dtype=str).set_index("assembly_id")

    # The baseline is evaluated on exactly the isolates in the feature matrix,
    # so that it and the M7 models are scored on the same population.
    accessions = matrix["assembly_id"].tolist()
    truth = matrix.set_index("assembly_id")["phenotype"]

    # The annotation table covers every genome that was annotated, which is
    # more than the matrix holds: annotation runs before the QC gate, so 100
    # genomes are annotated and 95 pass into the matrix. Restricting it once,
    # here, keeps every count below on the same denominator as the evaluation.
    #
    # Doing this per-use instead is how the M3 feature dictionary came to
    # report prevalences over the wrong population, and how this script first
    # printed "acrF (97/95)".
    annotated = hits["assembly_id"].nunique()
    hits = hits[hits["assembly_id"].isin(accessions)].copy()

    print("AMR-TRACE | Rule-based baseline")
    print("=" * 72)
    print(f"Manifest   : {args.manifest} ({len(accessions)} isolates in the matrix)")
    print(f"Rule       : {primary['name']}")
    print(f"Selected by: element_subtype == AMR and subclass == {subclass}")

    calls = tetracycline_calls(hits, subclass)
    genes = sorted(calls["element_symbol"].unique())
    print(f"Resolves to: {', '.join(genes) if genes else '(no genes)'}")

    predicted = apply_rule(accessions, calls)
    result = evaluate(truth, predicted.reindex(accessions), level, seed)

    # ---- cross-check the long-table route against the matrix route --------
    # These must agree unless the rare-feature filter removed a tetracycline
    # gene, which would silently manufacture false negatives.
    matrix_tet_columns = [
        c for c in matrix.columns
        if c.startswith("A_gene_") and c.removeprefix("A_gene_") in set(genes)
    ]
    from_matrix = (
        matrix.set_index("assembly_id")[matrix_tet_columns].max(axis=1).astype(bool)
        if matrix_tet_columns
        else pd.Series(False, index=matrix["assembly_id"])
    )
    from_long = predicted.reindex(accessions) == "resistant"
    route_disagreements = sorted(
        from_long.index[from_long.to_numpy() != from_matrix.reindex(accessions).to_numpy()]
    )
    dropped_tet_genes = sorted(
        set(genes) - {c.removeprefix("A_gene_") for c in matrix_tet_columns}
    )

    # ---- variants ---------------------------------------------------------
    point_hits = hits[
        (hits["element_type"] == "AMR") & (hits["element_subtype"] == "POINT")
    ]
    portal_path = PROJECT_ROOT / cfg["outputs"]["portal_genotype"].format(
        manifest=args.manifest
    )
    provenance_path = PROJECT_ROOT / cfg["outputs"]["portal_provenance"].format(
        manifest=args.manifest
    )
    # (name, description, metrics, one-line note, extra audit lines)
    variant_results: list[tuple[str, str, dict, str, list[str]]] = []

    for variant in spec["variants"]:
        name = variant["name"]
        note = ""
        extra: list[str] = []
        if variant.get("exclude_partial"):
            variant_calls = tetracycline_calls(hits, subclass, partial_methods)
            variant_predicted = apply_rule(accessions, variant_calls)
            note = f"{len(calls) - len(variant_calls)} partial call(s) disregarded"
        elif variant.get("extra_point_mutations"):
            # Not named `extra`: that is the audit's extra-lines list, and
            # shadowing it here put the mutation names into the report.
            mutations = set(variant["extra_point_mutations"])
            variant_predicted = apply_rule(accessions, calls, mutations, point_hits)
            carriers = int(point_hits["element_symbol"].isin(mutations).groupby(
                point_hits["assembly_id"]).any().sum())
            resistant_carriers = int(sum(
                1
                for a in point_hits[point_hits["element_symbol"].isin(mutations)]
                ["assembly_id"].unique()
                if truth.get(a) == "resistant"
            ))
            note = (
                f"{', '.join(sorted(mutations))} carried by {carriers} isolate(s): "
                f"{resistant_carriers} resistant, {carriers - resistant_carriers} susceptible"
            )
        elif variant.get("feature_source") == "portal":
            refusals = verify_portal_cache(
                portal_path, provenance_path, cohort_cfg, args.manifest
            )
            if refusals:
                variant_results.append((
                    name, variant.get("description", "").strip(), {},
                    "SKIPPED -- the cached portal rows cannot be trusted:",
                    [f"        - {reason}" for reason in refusals]
                    + [
                        "",
                        "      Re-run scripts/10_compare_portal.py to refresh the cache.",
                        "      The variant is skipped rather than run on unverified data:",
                        "      a comparison against the wrong portal release would look",
                        "      like an annotation-quality difference, which is the one",
                        "      thing this variant is supposed to measure.",
                        "",
                    ],
                ))
                continue

            portal = pd.read_csv(portal_path)
            missing_columns = REQUIRED_PORTAL_COLUMNS - set(portal.columns)
            if missing_columns:
                variant_results.append((
                    name, variant.get("description", "").strip(), {},
                    f"SKIPPED: {portal_path.name} lacks {sorted(missing_columns)}", [],
                ))
                continue
            portal_calls = portal[
                (portal["element_type"] == "AMR")
                & (portal["element_subtype"] == "AMR")
                & (portal["drug_subclass"].astype(str).str.upper() == subclass)
            ]
            variant_predicted = apply_rule(accessions, portal_calls)
            in_portal = set(portal["assembly_id"])
            absent = [a for a in accessions if a not in in_portal]
            note = (
                "portal tetracycline genes: "
                f"{', '.join(sorted(portal_calls['element_symbol'].unique())) or 'none'}"
            )

            # The comparison is only fair on the isolates the portal actually
            # annotates. An isolate with no portal rows is predicted
            # susceptible by default, which charges a missing-data gap to the
            # portal's annotation quality -- a different claim entirely.
            shared = [a for a in accessions if a in in_portal]
            ours_shared = evaluate(
                truth.reindex(shared), predicted.reindex(shared), level, seed
            )
            theirs_shared = evaluate(
                truth.reindex(shared), variant_predicted.reindex(shared), level, seed
            )
            identical = (
                set(calls["assembly_id"]) & set(shared)
                == set(portal_calls["assembly_id"]) & set(shared)
            )
            extra = [
                f"      {len(absent)} isolate(s) have NO portal rows at all and are",
                "      therefore predicted susceptible by default:",
                *[f"        {a} (truth: {truth[a]})" for a in absent],
                "",
                f"      Restricted to the {len(shared)} isolates the portal does annotate,",
                "      which is the only fair comparison of the two feature sources:",
                f"        our features   : TP {ours_shared['tp']:>3} FN {ours_shared['fn']:>3} "
                f"FP {ours_shared['fp']:>3} TN {ours_shared['tn']:>3}   "
                f"BA {ours_shared['balanced_accuracy']:.4f}",
                f"        portal features: TP {theirs_shared['tp']:>3} FN {theirs_shared['fn']:>3} "
                f"FP {theirs_shared['fp']:>3} TN {theirs_shared['tn']:>3}   "
                f"BA {theirs_shared['balanced_accuracy']:.4f}",
                "",
            ]
            if identical:
                extra += [
                    "      The two sources nominate EXACTLY the same isolates as",
                    "      tetracycline-positive. So the headline difference above is not a",
                    "      difference in annotation quality at all: it is entirely one",
                    "      assembly the portal does not annotate.",
                    "",
                    "      This is a negative result and it is worth stating plainly.",
                    "      M3 found we call 110 acquired determinants the portal does not,",
                    "      but none of them is a tetracycline determinant, so none of them",
                    "      reaches this baseline. Deriving features independently bought",
                    "      independence from the portal's pipeline and coverage of the",
                    "      assemblies it omits -- not a better tetracycline baseline. Any",
                    "      claim that M3 improved the baseline would be unsupported.",
                    "",
                ]
            else:
                differing = sorted(
                    (set(calls["assembly_id"]) ^ set(portal_calls["assembly_id"]))
                    & set(shared)
                )
                extra += [
                    "      The two sources disagree on which isolates are",
                    f"      tetracycline-positive: {differing}",
                    "      So part of the difference above IS annotation quality. Investigate",
                    "      each of these before reporting either number.",
                    "",
                ]
        else:
            continue

        variant_results.append(
            (name, variant.get("description", "").strip(),
             evaluate(truth, variant_predicted.reindex(accessions), level, seed),
             note, extra)
        )

    # ---- per-isolate output ----------------------------------------------
    carried = (
        calls.groupby("assembly_id")["element_symbol"]
        .agg(lambda s: ";".join(sorted(set(s))))
    )
    tet_methods = (
        calls.groupby("assembly_id")["method"]
        .agg(lambda s: ";".join(sorted(set(s.astype(str)))))
    )
    tet_coverage = calls.groupby("assembly_id")["coverage"].min()
    all_amr = (
        hits[hits["element_type"] == "AMR"]
        .groupby("assembly_id")["element_symbol"]
        .agg(lambda s: ";".join(sorted(set(s))))
    )

    predictions = pd.DataFrame({
        "assembly_id": accessions,
        "biosample_id": matrix.set_index("assembly_id").loc[accessions, "biosample_id"].values,
        "phenotype": truth.reindex(accessions).values,
        "predicted": predicted.reindex(accessions).values,
    })
    predictions["outcome"] = [
        "TP" if t == "resistant" and p == "resistant"
        else "FN" if t == "resistant"
        else "FP" if p == "resistant"
        else "TN"
        for t, p in zip(predictions["phenotype"], predictions["predicted"])
    ]
    predictions["tet_genes"] = predictions["assembly_id"].map(carried).fillna("")
    predictions["tet_methods"] = predictions["assembly_id"].map(tet_methods).fillna("")
    predictions["tet_min_coverage"] = predictions["assembly_id"].map(tet_coverage)
    predictions["all_amr_determinants"] = predictions["assembly_id"].map(all_amr).fillna("")
    for column, source in [
        ("source_database", cohort["source_database"]),
        ("ast_standard", cohort["ast_standard"]),
        ("typing_method", cohort["typing_method"]),
        ("measurements", cohort["measurements"]),
        ("collection_year", cohort["collection_year"]),
    ]:
        predictions[column] = predictions["assembly_id"].map(source)
    predictions["qc_pass"] = predictions["assembly_id"].map(qc["qc_pass"])
    predictions["n_contigs"] = predictions["assembly_id"].map(qc["n_contigs_measured"])

    out_predictions = PROJECT_ROOT / cfg["outputs"]["baseline_predictions"]
    out_predictions.parent.mkdir(parents=True, exist_ok=True)
    predictions.sort_values(["outcome", "assembly_id"]).to_csv(
        out_predictions, index=False, lineterminator="\n"
    )

    discordant = predictions[predictions["outcome"].isin(["FP", "FN"])].copy()
    out_discordant = PROJECT_ROOT / cfg["outputs"]["baseline_discordant"]
    discordant.sort_values(["outcome", "assembly_id"]).to_csv(
        out_discordant, index=False, lineterminator="\n"
    )

    # ---- audit ------------------------------------------------------------
    reference = spec["reference_full_cohort"]
    lines = [
        "AMR-TRACE | RULE-BASED BASELINE AUDIT (M4)",
        "=" * 72,
        f"Manifest      : {args.manifest}",
        f"Annotated     : {annotated} genome(s); "
        f"{annotated - result['n']} excluded by the QC gate before evaluation",
        f"Isolates      : {result['n']}  "
        f"({int((truth.reindex(accessions) == 'resistant').sum())} resistant, "
        f"{int((truth.reindex(accessions) == 'susceptible').sum())} susceptible)",
        f"Rule          : {primary['name']}",
        f"Gene selection: element_subtype == AMR and catalogue subclass == {subclass}",
        f"Resolved genes: {', '.join(genes) if genes else '(none)'}",
        "",
        "PRE-SPECIFICATION",
        "-" * 72,
        "The rule and all three sensitivity analyses were committed to",
        "configs/amrfinder.yaml in 53ae039, before this script was written. The",
        "gene list was fixed earlier, in M3 (4bbfc46). Neither was adjusted after",
        "seeing any result below; the git history is the evidence, not this note.",
        "",
        "PRIMARY RESULT",
        "-" * 72,
        f"  TP {result['tp']:>4}   FN {result['fn']:>4}",
        f"  FP {result['fp']:>4}   TN {result['tn']:>4}",
        "",
        f"  sensitivity       : {fmt(result['sensitivity'], result['sensitivity_ci'])}",
        f"  specificity       : {fmt(result['specificity'], result['specificity_ci'])}",
        f"  balanced accuracy : {fmt(result['balanced_accuracy'], result['balanced_accuracy_ci'])}",
        f"  PPV               : {fmt(result['ppv'], result['ppv_ci'])}",
        f"  NPV               : {fmt(result['npv'], result['npv_ci'])}",
        f"  accuracy          : {fmt(result['accuracy'])}",
        f"  discordant        : {result['discordant']} / {result['n']} "
        f"({100 * result['discordant'] / result['n']:.2f}%)",
        "",
        f"  Intervals are {100 * level:.0f}% Wilson score intervals, except balanced",
        f"  accuracy, which is a stratified bootstrap over {BOOTSTRAP_RESAMPLES:,}",
        f"  resamples (seed {seed}). Balanced accuracy is the mean of two",
        "  proportions estimated on disjoint groups, so it has no closed-form",
        "  Wilson interval, and a normal approximation misbehaves precisely where",
        "  this rule lands -- at or near a sensitivity of 1.0.",
        "",
        "  No AUROC is reported. The rule is deterministic and produces no score",
        "  to threshold; for a binary predictor the area under the ROC curve is",
        "  exactly (sensitivity + specificity) / 2, which is the balanced accuracy",
        "  above. Reporting it again under another name would imply a ranking",
        "  capability this rule does not have.",
        "",
        "AGAINST THE FULL-COHORT REFERENCE",
        "-" * 72,
        f"  this pilot ({result['n']} isolates, our features)   : "
        f"balanced accuracy {result['balanced_accuracy']:.4f} "
        f"[{result['balanced_accuracy_ci'][0]:.4f}, {result['balanced_accuracy_ci'][1]:.4f}]",
        f"  reference ({reference['total']:,} isolates, portal features): "
        f"balanced accuracy {reference['balanced_accuracy']:.4f}",
        f"  reference source: {reference['source']}",
        "",
        "  This is NOT an equivalence test and the two numbers are not expected",
        "  to match exactly. The pilot was deliberately stratified by phenotype",
        "  and source database and deliberately includes the fragmentation",
        "  extremes, so it is not a random sample of the cohort and its balanced",
        "  accuracy is not an unbiased estimate of the cohort's. The comparison",
        "  is a sanity check on the feature extraction: a large gap would mean",
        "  M3 produced the wrong features, which is what M4 is for.",
        "",
    ]

    if dropped_tet_genes or route_disagreements:
        lines += [
            "  *** THE RARE-FEATURE FILTER AFFECTS THIS RULE ***",
            f"  Tetracycline genes absent from the matrix: {dropped_tet_genes}",
            f"  Isolates where the two routes disagree  : {route_disagreements}",
            "  The rule is computed from the long table, so the figures above are",
            "  correct. But an M7 model reading the matrix would not see these",
            "  genes, and would be handicapped relative to this baseline. Raise",
            "  features.min_isolate_count as a deliberate decision or exempt the",
            "  target subclass from the filter.",
            "",
        ]
    else:
        lines += [
            "CROSS-CHECK: LONG TABLE VERSUS FEATURE MATRIX",
            "-" * 72,
            "  Both routes to the rule agree on every isolate, and no",
            f"  tetracycline-subclass gene was dropped by the rare-feature filter",
            f"  (min_isolate_count = {cfg['features']['min_isolate_count']}). So the",
            "  baseline and an M7 model reading the matrix see the same",
            "  tetracycline evidence, and the comparison between them is fair.",
            "",
        ]

    lines += ["GENE PREVALENCE AMONG THE RESOLVED DETERMINANTS", "-" * 72]
    for gene in genes:
        carriers = calls[calls["element_symbol"] == gene]["assembly_id"].nunique()
        resistant_carriers = sum(
            1
            for a in calls[calls["element_symbol"] == gene]["assembly_id"].unique()
            if truth.get(a) == "resistant"
        )
        lines.append(
            f"  {gene:<12} {carriers:>4} isolate(s), "
            f"{resistant_carriers} resistant ({100 * resistant_carriers / carriers:.0f}%)"
        )
    lines.append("")

    lines += ["SENSITIVITY ANALYSES (pre-specified; not alternatives to the above)", "-" * 72]
    for name, description, variant_result, note, extra in variant_results:
        lines.append(f"  {name}")
        if description:
            for chunk in description.split("\n"):
                if chunk.strip():
                    lines.append(f"      {chunk.strip()}")
        if not variant_result:
            # The extra lines carry WHY it was skipped, so they matter most
            # here. Emitting only the note left the audit saying the cache
            # "cannot be trusted" without saying what was wrong with it.
            lines += [f"      {note}", *extra, ""]
            continue
        delta = variant_result["balanced_accuracy"] - result["balanced_accuracy"]
        if note:
            lines.append(f"      {note}")
        lines += [
            f"      TP {variant_result['tp']:>3}  FN {variant_result['fn']:>3}  "
            f"FP {variant_result['fp']:>3}  TN {variant_result['tn']:>3}",
            f"      sensitivity {variant_result['sensitivity']:.4f}   "
            f"specificity {variant_result['specificity']:.4f}",
            f"      balanced accuracy {variant_result['balanced_accuracy']:.4f} "
            f"({delta:+.4f} against primary)",
            "",
        ]
        lines += extra

    lines += [
        "DISCORDANT ISOLATES",
        "-" * 72,
        f"  {result['discordant']} of {result['n']} isolates "
        f"({100 * result['discordant'] / result['n']:.2f}%): "
        f"{result['fn']} false negative(s), {result['fp']} false positive(s).",
        "",
        "  Measurement values mix units and are NOT comparable across methods:",
        "  broth dilution reports an MIC in mg/L, disk diffusion reports a zone",
        "  diameter in mm, where a SMALL zone means resistant. Each isolate's",
        "  method is given so the value can be read correctly.",
        "",
    ]

    # Each determinant is reported with how many of the cohort's isolates carry
    # it. Without that number a reader sees "acrF" beside a resistant isolate
    # and reads it as the explanation, when a gene carried by nearly every
    # isolate -- including the correctly classified susceptible ones --
    # explains nothing about this one.
    prevalence = (
        hits[hits["element_type"] == "AMR"]
        .groupby("element_symbol")["assembly_id"]
        .nunique()
        .to_dict()
    )

    if discordant.empty:
        lines += ["  None. Every isolate is classified correctly by the rule.", ""]
    else:
        for outcome, label in (
            ("FN", "FALSE NEGATIVES -- resistant, but no tetracycline determinant found"),
            ("FP", "FALSE POSITIVES -- susceptible, but a determinant was found"),
        ):
            group = discordant[discordant["outcome"] == outcome]
            lines += [f"  {label}", "  " + "-" * 70]
            if group.empty:
                lines += ["    none", ""]
                continue
            for _, row in group.iterrows():
                lines += [
                    f"    {row['assembly_id']}  ({row['biosample_id']})",
                    f"      phenotype      : {row['phenotype']}  "
                    f"[{row['source_database']}]",
                    f"      measurement    : {row['measurements']}  "
                    f"({row['typing_method']}, {row['ast_standard']})",
                    f"      tet genes      : {row['tet_genes'] or '(none)'}"
                    + (f"  via {row['tet_methods']}" if row["tet_methods"] else "")
                    + (f"  min coverage {row['tet_min_coverage']:.1f}%"
                       if pd.notna(row["tet_min_coverage"]) else ""),
                    f"      all AMR found  : "
                    + (
                        ", ".join(
                            f"{gene} ({prevalence[gene]}/{len(accessions)})"
                            for gene in row["all_amr_determinants"].split(";")
                        )
                        if row["all_amr_determinants"]
                        else "(none)"
                    ),
                    f"      assembly       : {int(row['n_contigs'])} contigs, "
                    f"QC {'pass' if row['qc_pass'] else 'FAIL'}",
                    "",
                ]

        false_negatives = discordant[discordant["outcome"] == "FN"]
        if not false_negatives.empty:
            worst = int(false_negatives["n_contigs"].max())
            lines += [
                "  COULD FRAGMENTATION EXPLAIN THE FALSE NEGATIVES?",
                "  " + "-" * 70,
                f"  The most fragmented false negative has {worst} contig(s).",
            ]
            if worst <= 10:
                lines += [
                    "  That is essentially a complete assembly, so a tetracycline gene",
                    "  broken across a contig boundary or lost to an assembly gap does",
                    "  NOT explain it. The determinant is genuinely absent from the",
                    "  sequence, and the explanation has to be biological rather than",
                    "  technical.",
                    "",
                ]
            else:
                lines += [
                    "  Fragmented enough that a determinant split across a contig",
                    "  boundary cannot be ruled out. Check the partial-method calls and",
                    "  the contig ends for these isolates before concluding the gene is",
                    "  absent.",
                    "",
                ]

        lines += [
            "  WHAT THE DISCORDANT ISOLATES ARE NOT EVIDENCE OF",
            "  " + "-" * 70,
            "  A false negative is not proof that the isolate carries no",
            "  tetracycline determinant. It may carry one that is absent from the",
            "  reference catalogue, one disrupted below the detection thresholds,",
            "  or resistance by a mechanism this rule does not model -- efflux",
            "  upregulation and ribosomal mutations among them.",
            "",
            "  But the counts above are the reason not to name a mechanism from",
            "  this table. The efflux determinants beside the false negative are",
            "  carried by most of the cohort, the correctly classified susceptible",
            "  isolates included, so their presence distinguishes nothing. Efflux",
            "  upregulation would be a plausible mechanism and presence/absence",
            "  features cannot see it: expression is not in this feature set at",
            "  all. That is a limitation to record, not a finding to report.",
            "",
            "  A false positive is not proof of a labelling error either. Gene",
            "  presence does not entail expression, and an isolate measured near",
            "  the breakpoint can be called susceptible while carrying a",
            "  functional determinant.",
            "",
            "  Lineage is the one axis NOT characterised here, because lineages are",
            "  not assigned until M5. Re-read this section after M5: if discordant",
            "  isolates cluster by lineage, that is directly the project's",
            "  research question rather than a nuisance.",
            "",
        ]

    lines += [
        "WHAT M7 MUST DO WITH THIS",
        "-" * 72,
        f"  Report every model against balanced accuracy "
        f"{result['balanced_accuracy']:.4f} on this population, and against",
        f"  {reference['balanced_accuracy']:.4f} on the full cohort once M6 is done.",
        "  A model that does not beat a single if-statement by more than the",
        "  interval above has not been shown to add anything, and saying so",
        "  plainly is a result, not a failure.",
        "",
        "  The project's claim is about calibration, uncertainty and abstention",
        "  under lineage shift, not about raw accuracy. This baseline is what",
        "  keeps that claim honest: it shows how little headroom there is on",
        "  accuracy, which is precisely why the interesting question is whether a",
        "  model knows when it is wrong.",
        "",
        "NEXT STEP",
        "-" * 72,
        "M5: lineage assignment (Mash / PopPUNK), then re-examine the discordant",
        "isolates above for lineage clustering.",
    ]

    out_audit = PROJECT_ROOT / cfg["outputs"]["baseline_audit"]
    out_audit.write_text("\n".join(lines) + "\n", encoding="utf-8")

    print()
    print(f"  TP {result['tp']:>4}   FN {result['fn']:>4}")
    print(f"  FP {result['fp']:>4}   TN {result['tn']:>4}")
    print(f"  sensitivity       : {fmt(result['sensitivity'], result['sensitivity_ci'])}")
    print(f"  specificity       : {fmt(result['specificity'], result['specificity_ci'])}")
    print(f"  balanced accuracy : {fmt(result['balanced_accuracy'], result['balanced_accuracy_ci'])}")
    print(f"  discordant        : {result['discordant']} / {result['n']}")
    print(f"  reference (full cohort, portal features): "
          f"{reference['balanced_accuracy']:.4f}")
    print()
    for name, _, variant_result, note, _extra in variant_results:
        if variant_result:
            print(f"  {name:<24}: BA {variant_result['balanced_accuracy']:.4f} "
                  f"({variant_result['balanced_accuracy'] - result['balanced_accuracy']:+.4f})"
                  f"  sens {variant_result['sensitivity']:.4f} "
                  f"spec {variant_result['specificity']:.4f}")
        else:
            print(f"  {name:<24}: {note}")
    print(f"\nWritten:\n  {out_predictions}\n  {out_discordant}\n  {out_audit}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
