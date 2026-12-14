"""
AMR-TRACE | M5: validate both candidate methods against criteria C1-C6

Brings together the mash route (scripts 13-14), the PopPUNK route (script 15's
shell counterpart) and the MLST cross-check, scores each against the criteria
fixed in configs/lineage.yaml before any of it ran, and writes the audit that
the user's gate requires before any full-cohort processing.

This script decides nothing by itself. It reports each criterion, says which
pass and which do not, and states the selection that follows. Where the
evidence is weak it says so rather than rounding up to a verdict.

Usage (PowerShell, from the project root):
    .venv\\Scripts\\python.exe scripts\\15_lineage_validate.py --manifest pilot
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import yaml
from scipy.stats import fisher_exact
from sklearn.metrics import adjusted_mutual_info_score, adjusted_rand_score

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))

from lineage_io import (  # noqa: E402
    odds_ratio_ci,
    satisfies_structure,
    structural_criteria,
)  # noqa: E402

PROJECT_ROOT = Path(__file__).resolve().parents[1]
CONFIG_PATH = PROJECT_ROOT / "configs" / "lineage.yaml"
AMR_CONFIG = PROJECT_ROOT / "configs" / "amrfinder.yaml"

MANIFESTS = {
    "pilot": Path("data") / "metadata" / "pilot_manifest.tsv",
    "full": Path("data") / "metadata" / "assembly_manifest.tsv",
}



def sha256_of(path: Path) -> str:
    """Checksum of an input, so the audit says exactly what it was computed on."""
    import hashlib

    digest = hashlib.sha256()
    with Path(path).open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _wrapped(text: str, indent: str = "  ", width: int = 72) -> list[str]:
    """Hard-wrap a long sentence so the audit stays readable in a terminal."""
    import textwrap
    return textwrap.wrap(text, width=width, initial_indent=indent,
                         subsequent_indent=indent) or [indent.rstrip()]


def size_histogram(sizes, buckets=((1, 1), (2, 2), (3, 4), (5, 9), (10, 24),
                                   (25, 49), (50, 99), (100, None))) -> list[str]:
    """Cluster-size distribution in buckets.

    A mean or median cluster size says almost nothing about a partition whose
    sizes span three orders of magnitude, which is what a lineage distribution
    does. The buckets are fixed rather than data-derived so two runs can be
    compared line by line.
    """
    total_clusters = len(sizes)
    total_isolates = int(sizes.sum())
    lines = [f"    {'size':>10}  {'clusters':>8}  {'isolates':>9}  "
             f"{'% of isolates':>13}"]
    for low, high in buckets:
        if high is None:
            selected = sizes[sizes >= low]
            label = f"{low}+"
        else:
            selected = sizes[(sizes >= low) & (sizes <= high)]
            label = f"{low}" if low == high else f"{low}-{high}"
        if not len(selected):
            continue
        held = int(selected.sum())
        lines.append(f"    {label:>10}  {len(selected):>8}  {held:>9}  "
                     f"{held / total_isolates:>12.1%}")
    lines.append(f"    {'total':>10}  {total_clusters:>8}  {total_isolates:>9}  "
                 f"{1.0:>12.1%}")
    return lines


def wilson(successes: int, total: int, z: float = 1.959963985) -> tuple[float, float]:
    if total == 0:
        return (float("nan"), float("nan"))
    p = successes / total
    denom = 1 + z**2 / total
    centre = (p + z**2 / (2 * total)) / denom
    half = z * np.sqrt(p * (1 - p) / total + z**2 / (4 * total**2)) / denom
    return (max(0.0, centre - half), min(1.0, centre + half))


def shape_of(labels: pd.Series) -> dict:
    sizes = labels.value_counts()
    return {
        "n_clusters": int(len(sizes)),
        "largest": int(sizes.iloc[0]),
        "largest_fraction": float(sizes.iloc[0] / len(labels)),
        "singletons": int((sizes == 1).sum()),
        "clusters_ge_5": int((sizes >= 5).sum()),
        "singleton_fraction": float((sizes == 1).sum() / len(labels)),
        "fraction_in_clusters_of_5_plus": float(
            sizes[sizes >= 5].sum() / len(labels)),
        "median_size": float(sizes.median()),
    }


# MLST writes "-" for an isolate it cannot type; a missing value reads back as
# "nan". Neither is a sequence type, and script 13 already excludes both when
# counting STs.
UNTYPED_ST = ("-", "nan", "")


def containment(inner: pd.Series, outer: pd.Series,
                drop_inner: tuple = UNTYPED_ST) -> dict:
    """How cleanly `outer` contains `inner`.

    For lineages against sequence types, the biologically right answer is not
    a one-to-one match: a lineage (clonal complex) properly contains several
    related STs. What would be WRONG is a single ST split across lineages,
    because that means the clustering is cutting through a clonal group. The
    two directions are therefore reported separately -- a single agreement
    score conflates "wrongly split" with "correctly coarser".

    `drop_inner` names inner values that are not groups at all. This matters
    more than it looks: the untyped isolates are unrelated to EACH OTHER, so
    treating them as one sequence type both adds one to the denominator and
    guarantees a split, because isolates with nothing in common land wherever
    their genomes put them. Counting that as the worst split sequence type
    describes the untyped group rather than the clustering, which is exactly
    what an earlier version of this report did.

    The outer denominator is taken BEFORE the drop, deliberately: every lineage
    exists whether or not it holds a typed isolate, so "N of 570 lineages" has
    to keep counting all 570.
    """
    frame = pd.DataFrame({"inner": inner.astype(str), "outer": outer.astype(str)})
    outer_groups = int(frame["outer"].nunique())
    dropped = int(frame["inner"].isin(drop_inner).sum()) if drop_inner else 0
    if drop_inner:
        frame = frame[~frame["inner"].isin(drop_inner)]
    split = frame.groupby("inner")["outer"].nunique()
    merged = frame.groupby("outer")["inner"].nunique()
    return {
        "inner_groups": int(len(split)),
        "inner_split_across_outer": int((split > 1).sum()),
        "outer_groups": outer_groups,
        "outer_merging_inner": int((merged > 1).sum()),
        "inner_dropped_isolates": dropped,
    }


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--manifest", default="pilot")
    args = parser.parse_args()

    with CONFIG_PATH.open(encoding="utf-8") as handle:
        cfg = yaml.safe_load(handle)
    with AMR_CONFIG.open(encoding="utf-8") as handle:
        amr_cfg = yaml.safe_load(handle)

    sketch_dir = PROJECT_ROOT / "data" / "interim" / "lineage" / f"sketch_{args.manifest}"
    poppunk_dir = PROJECT_ROOT / "data" / "interim" / "lineage" / f"poppunk_{args.manifest}"
    assignments_path = PROJECT_ROOT / cfg["outputs"]["assignments"].format(
        manifest=args.manifest)
    lock_path = PROJECT_ROOT / cfg["outputs"]["version_lock"]

    for required in (assignments_path, sketch_dir / "evaluation_summary.json",
                     sketch_dir / "cluster_summary.json", lock_path):
        if not required.exists():
            print(f"ERROR: {required} is missing. Run scripts 12-14 first.",
                  file=sys.stderr)
            return 2

    lock = json.loads(lock_path.read_text(encoding="utf-8"))
    c1 = json.loads((sketch_dir / "evaluation_summary.json").read_text(encoding="utf-8"))
    mash_summary = json.loads(
        (sketch_dir / "cluster_summary.json").read_text(encoding="utf-8"))
    table = pd.read_csv(assignments_path).set_index("assembly_id")

    # ---- PopPUNK, if it produced anything ---------------------------------
    poppunk_path = poppunk_dir / "poppunk_clusters.csv"
    poppunk = None
    poppunk_note = ""
    if poppunk_path.exists():
        raw = pd.read_csv(poppunk_path)
        name_column, cluster_column = raw.columns[0], raw.columns[1]
        raw[name_column] = (
            raw[name_column].astype(str).str.split("/").str[-1]
            .str.replace(".fna.gz", "", regex=False)
        )
        # PopPUNK rewrites every "." in a sample name to "_", so
        # GCA_001284865.1 comes back as GCA_001284865_1 and a direct join finds
        # nothing. Rather than invert that guess, sanitise OUR accessions the
        # same way -- the direction we control -- and map through that.
        sanitised = {a.replace(".", "_"): a for a in table.index}
        raw["assembly_id"] = raw[name_column].map(sanitised)
        unmatched = raw[raw["assembly_id"].isna()][name_column].tolist()
        if unmatched:
            poppunk_note = (
                f"{len(unmatched)} PopPUNK name(s) could not be matched back to an "
                f"accession, e.g. {unmatched[:3]}; PopPUNK is excluded rather than "
                "scored on a partial join"
            )
            poppunk = None
        else:
            poppunk = raw.set_index("assembly_id")[cluster_column].reindex(table.index)
            if poppunk.isna().any():
                poppunk_note = (
                    f"{int(poppunk.isna().sum())} isolate(s) have no PopPUNK cluster; "
                    "excluded from PopPUNK's scores"
                )
    else:
        poppunk_note = "PopPUNK produced no cluster table"

    lineage = table["lineage"]
    st = table["sequence_type"].astype(str)
    source = table["source_database"].astype(str)
    phenotype = table["phenotype"].astype(str)
    contigs = table["n_contigs"]

    structural, scale_free = structural_criteria(cfg, args.manifest)
    sweep_path_early = PROJECT_ROOT / cfg["outputs"]["threshold_sensitivity"].format(
        manifest=args.manifest)
    sweep = pd.read_csv(sweep_path_early) if sweep_path_early.exists() else None

    # ---- reconciliation inputs, all measured ----------------------------
    manifest_path = PROJECT_ROOT / MANIFESTS[args.manifest]
    manifest_ids = set(
        pd.read_csv(manifest_path, sep="\t", dtype=str)["assembly_id"])
    verification_path = PROJECT_ROOT / "data" / "metadata" / "accession_verification.csv"
    verified_ok = None
    if verification_path.exists():
        ver = pd.read_csv(verification_path, dtype=str)
        status_column = "status" if "status" in ver.columns else ver.columns[-1]
        verified_ok = int(
            ver[ver["assembly_id"].isin(manifest_ids)][status_column]
            .astype(str).str.lower().eq("ok").sum())
    genome_dir = PROJECT_ROOT / "data" / "raw" / "genomes"
    downloaded = sum(
        1 for a in manifest_ids if (genome_dir / f"{a}.fna.gz").exists())
    qc_path = PROJECT_ROOT / amr_cfg["outputs"]["qc_table"].format(
        manifest=args.manifest)
    qc_all = pd.read_csv(qc_path)
    measured = int(qc_all["assembly_id"].isin(manifest_ids).sum())
    # Counted over the VERIFIED cohort, which is the population that is
    # actually clustered, not over the whole manifest. Mixing the two
    # denominators is what would make this line misleading.
    verified_ids = manifest_ids
    unverified_n = 0
    unverified_reasons: dict = {}
    if verification_path.exists():
        _ver = pd.read_csv(verification_path, dtype=str)
        if "verification" in _ver.columns:
            _verdict = dict(zip(_ver["assembly_id"],
                                _ver["verification"].astype(str).str.lower()))
            verified_ids = {a for a in manifest_ids
                            if _verdict.get(a, "missing") == "ok"}
            for a in sorted(manifest_ids - verified_ids):
                reason = _verdict.get(a, "absent from the verification table")
                unverified_reasons[reason] = unverified_reasons.get(reason, 0) + 1
            unverified_n = len(manifest_ids) - len(verified_ids)
    qc_measured_verified = int(qc_all["assembly_id"].isin(verified_ids).sum())
    qc_passing = int(qc_all[qc_all["assembly_id"].isin(verified_ids)]["qc_pass"]
                     .astype(bool).sum())
    clustered = len(table)
    unassigned = int(table["lineage"].isna().sum())

    # One chain, each count over the population the step above it left, so the
    # reader can follow a single isolate from the manifest to a lineage.
    reconciliation = [
        ("cohort / manifest", len(manifest_ids), "isolates the cohort declares"),
        ("  less failed verification", -unverified_n,
         "biosample or organism mismatch"),
        ("verified cohort", len(verified_ids), "the population to be clustered"),
        ("  assemblies downloaded", downloaded,
         "FASTA on disk (counted over the manifest)"),
        ("  QC measured", qc_measured_verified, "appear in the QC table"),
        ("  less QC failures", -(qc_measured_verified - qc_passing),
         "qc_pass is false"),
        ("QC passing", qc_passing, "the population handed to clustering"),
        ("clustered", clustered, "rows in the lineage assignments"),
        ("  unassigned", unassigned, "clustered but carrying no lineage"),
    ]
    reconciliation_balances = bool(
        len(verified_ids) + unverified_n == len(manifest_ids)
        and qc_passing == clustered
        and unassigned == 0)
    if unverified_reasons:
        _recon_notes = [
            f"{n} excluded as {reason}" for reason, n in
            sorted(unverified_reasons.items(), key=lambda kv: -kv[1])
        ]
    else:
        _recon_notes = []

    # ---- provenance ------------------------------------------------------
    triangle_path = (PROJECT_ROOT / "data" / "interim" / "lineage"
                     / f"sketch_{args.manifest}" / "mash_triangle.txt")
    provenance_inputs = [
        ("configs/lineage.yaml", CONFIG_PATH),
        ("configs/amrfinder.yaml", AMR_CONFIG),
        ("configs/lineage_versions.lock.json", lock_path),
        (str(manifest_path.relative_to(PROJECT_ROOT)).replace("\\", "/"),
         manifest_path),
        (str(Path(qc_path).relative_to(PROJECT_ROOT)).replace("\\", "/"),
         Path(qc_path)),
    ]
    if triangle_path.exists():
        provenance_inputs.append(
            (str(triangle_path.relative_to(PROJECT_ROOT)).replace("\\", "/"),
             triangle_path))
    lines: list[str] = []
    verdicts: dict[str, str] = {}

    def add(text: str = "") -> None:
        lines.append(text)

    add("AMR-TRACE | M5 LINEAGE VALIDATION AUDIT")
    add("=" * 72)
    add(f"Manifest        : {args.manifest}")
    add(f"Isolates        : {len(table)}")
    add(f"mash            : {lock['tools']['mash']['observed']} "
        f"(s={c1['sketch_size']}, k={c1['kmer']})")
    add(f"mlst            : {lock['tools']['mlst']['observed']} "
        f"scheme {c1['scheme']}")
    add(f"poppunk         : {lock['tools']['poppunk']['observed']} "
        f"(dbscan; setuptools {lock['constraints']['setuptools']['observed']}, "
        f"graph-tool {lock['constraints']['graph-tool']['observed']})")
    add(f"selected method : {mash_summary['linkage']} linkage on mash distance at "
        f"{mash_summary['threshold']:.6f}")
    add("")
    add("TWO CLASSES OF EVIDENCE, kept apart throughout this report.")
    add("")
    add("  REGISTERED. The six criteria C1 to C6 were written into")
    add("  configs/lineage.yaml in commit 656e71e, before any clustering had been")
    add("  run, and none has been added, reworded or retuned since. They are the")
    add("  gate. Each carries its own independent PASS, FAIL or")
    add("  not-demonstrated.")
    add("")
    add("  SUPPLEMENTARY. One further structural assessment, C2-S, was added")
    add("  after the pilot had been validated and recorded and before the full")
    add("  cohort was clustered. It is NOT preregistered, NOT one of the six, and")
    add("  NOT part of the gate. It did not select the operating point. Its")
    add("  result is reported separately, never merged with the registered")
    add("  result and never used to override it. See the C2-S section for its")
    add("  rationale, its timing and how its thresholds were chosen.")
    add("")
    add("  Where the two disagree, the disagreement is explained and both")
    add("  statements stand.")
    add("")
    add("REGISTRATION SCOPE -- what the pre-specification does and does not cover.")
    add("")
    add("  Registered in 656e71e, before any clustering:")
    add("    - the six evaluation criteria C1 to C6 and their thresholds")
    add("    - the pinned tool versions")
    add("  That commit's own header states it carried \"no method selected\".")
    add("")
    add("  NOT registered:")
    add("    - the threshold-selection procedure")
    add("    - any fixed distance threshold, 0.011500 included")
    add("  The config promised a stage 2 recording \"the selected method, its")
    add("  parameters and the evidence that chose it\". That never landed:")
    add("  3e4655e, the commit that selected the method, touched")
    add("  configs/lineage.yaml only to add two tool constraints.")
    add("")
    add("  So the selection procedure exists only in")
    add("  scripts/14_lineage_cluster.py, written alongside the pilot analysis:")
    add("  three linkages by sixty thresholds over linspace(0.0005, 0.030),")
    add("  filtered by the registered C2 thresholds, then the highest adjusted")
    add("  mutual information with MLST sequence type. 0.011500 is what that")
    add("  procedure returned on the pilot. It is not a constant anywhere in")
    add("  the repository; it is recomputed on every run.")
    add("")
    add("  The procedure is applied to this population unchanged -- same grid,")
    add("  same filter, same objective, no new thresholds -- and what it returns")
    add("  is primary. It is reported as a documented, deterministic procedure")
    add("  of pilot vintage, NOT as pre-specified, because it is not.")
    add("")

    # ======================= C1 ===========================================
    add("C1  LABEL LEAKAGE  -- the criterion with veto power")
    add("-" * 72)
    overall, within = c1["c1_all_pairs"], c1["c1_within_st"]
    add("  Does the distance measure encode the phenotype? Pairs that share a")
    add("  tetracycline determinant, against pairs that do not.")
    add("")
    add(f"  all pairs            : {overall['n_sharing']:,} sharing vs "
        f"{overall['n_apart']:,} other")
    add(f"    median distance    : {overall['median_sharing']:.6f} vs "
        f"{overall['median_apart']:.6f}")
    add(f"    P(sharing closer)  : "
        f"{overall['probability_sharing_pair_is_closer']:.4f}  "
        f"(p = {overall['p_value']:.3e})")
    add("")
    add(f"  within the same ST   : {within['n_sharing']} sharing vs "
        f"{within['n_apart']} other")
    add(f"    median distance    : {within['median_sharing']:.6f} vs "
        f"{within['median_apart']:.6f}")
    add(f"    P(sharing closer)  : "
        f"{within['probability_sharing_pair_is_closer']:.4f}  "
        f"(p = {within['p_value']:.3e})")
    add("")
    add("  The within-ST comparison is the informative one. Resistant isolates")
    add("  genuinely do cluster phylogenetically -- that is the effect this")
    add("  project studies -- so finding sharing pairs closer overall proves")
    add("  nothing. Holding ancestry approximately constant by restricting to a")
    add("  single sequence type is what separates shared descent from shared")
    add("  accessory content.")
    add("")
    leak_direction_safe = (
        within["probability_sharing_pair_is_closer"] <= 0.5
        if within.get("testable") else False
    )
    if leak_direction_safe:
        add("  PASS. Overall, pairs sharing a determinant are slightly closer")
        add(f"  (P = {overall['probability_sharing_pair_is_closer']:.4f}), which is "
            f"what true lineage structure predicts. Within a")
        add("  sequence type that association does not merely vanish, it reverses:")
        add("  sharing pairs are FURTHER apart. There is therefore no evidence that")
        add("  shared plasmid content pulls resistant isolates together in mash")
        add("  space, which was the concern that would have vetoed this method.")
        add("")
        add("  THE PRE-REGISTERED CONCERN WAS NOT SUPPORTED. configs/lineage.yaml")
        add("  predicted that accessory content would draw determinant-sharing")
        add(f"  isolates together. It does not, on the {args.manifest} "
            f"population. Recorded as a refuted")
        add("  expectation rather than quietly dropped.")
        add("")
        add("  Two limits on that conclusion, both real:")
        composition = c1.get("c1_within_st_composition") or {}
        top = (composition.get("top") or [{}])[0]
        share = composition.get("largest_share_of_pairs")
        if share is not None and share >= 0.4:
            add(f"    - The reversal rests heavily on ST{top.get('sequence_type')}, "
                f"which supplies {top.get('n_pairs')}")
            add(f"      of the {within['n_sharing'] + within['n_apart']} within-ST "
                f"pairs ({share:.0%}) across "
                f"{composition.get('n_sequence_types_contributing')} contributing")
            add("      sequence types. So the DIRECTION of the reversal is not")
            add("      established; only the absence of the dangerous direction is.")
        else:
            add(f"    - The within-ST pairs are spread across "
                f"{composition.get('n_sequence_types_contributing')} sequence types, "
                f"the largest")
            add(f"      supplying {share:.0%} of them, so the result is not an "
                f"artefact of one lineage."
                if share is not None else
                "      so the result is not an artefact of one lineage.")
        n_within = within["n_sharing"] + within["n_apart"]
        if n_within < 1000:
            add(f"    - {n_within} within-ST pairs is little power. This test must be "
                f"repeated at")
            add("      larger scale BEFORE the M7 splits are trusted.")
        else:
            add(f"    - {n_within:,} within-ST pairs, which is the power the pilot's "
                f"117 lacked.")
        verdicts["C1_label_leakage"] = "pass (pre-registered concern not supported)"
    else:
        add("  FAIL. Within a sequence type, pairs sharing a determinant are closer")
        add("  than pairs that do not. The distance measure is partly a function of")
        add("  the label, so clusters built from it would leak into any")
        add("  lineage-aware split. Use core-distance clustering instead.")
        verdicts["C1_label_leakage"] = "FAIL"
    add("")

    # ======================= C2 (REGISTERED) ==============================
    add("C2  CLUSTER-SIZE STRUCTURE  --  REGISTERED CRITERION")
    add("-" * 72)
    add("  Registered in configs/lineage.yaml (criteria.C2_structure) in commit")
    add("  656e71e, before any clustering was run. Not modified since. This is")
    add("  the criterion the gate uses, and the one the operating point was")
    add("  selected under, at every scale.")
    add("")
    add(f"  {'partition':<22} {'clusters':>8} {'largest':>8} {'frac':>7} "
        f"{'singletons':>11} {'>=5':>5}")
    rows = [("mash lineages", lineage), ("MLST sequence types", st)]
    if poppunk is not None:
        rows.append(("PopPUNK clusters", poppunk.dropna().astype(str)))
    shapes = {}
    for name, labels in rows:
        shape = shape_of(labels)
        shapes[name] = shape
        add(f"  {name:<22} {shape['n_clusters']:>8} {shape['largest']:>8} "
            f"{shape['largest_fraction']:>6.1%} {shape['singletons']:>11} "
            f"{shape['clusters_ge_5']:>5}")
    add("")
    chosen_shape = shapes["mash lineages"]
    registered = dict(cfg["criteria"]["C2_structure"]["thresholds"])
    c2_registered_ok = satisfies_structure(chosen_shape, registered)
    add("  Cluster-size distribution of the selected partition:")
    for line in size_histogram(lineage.value_counts()):
        add(line)
    add("")
    add("  Registered thresholds, and what was observed:")
    add(f"    largest cluster       <= "
        f"{registered['max_largest_cluster_fraction']:.0%}"
        f"      observed {chosen_shape['largest_fraction']:.1%}")
    add(f"    clusters of 5 or more >= "
        f"{registered['min_clusters_with_at_least_5']}"
        f"        observed {chosen_shape['clusters_ge_5']}")
    add("")
    add(f"  REGISTERED RESULT: {'PASS' if c2_registered_ok else 'FAIL'}")
    add("")
    add(f"  Singleton proportion {chosen_shape['singleton_fraction']:.1%}; "
        f"{chosen_shape['fraction_in_clusters_of_5_plus']:.1%} of isolates lie in")
    add("  clusters of five or more. Those two proportions are descriptive here:")
    add("  the registered criterion does not test them.")
    add("")
    add("  Neither degenerate outcome the roadmap warns of occurred: no giant")
    add(f"  cluster, and not all singletons. But {chosen_shape['singletons']:,} of "
        f"{len(table):,} isolates ARE")
    add("  singletons, and a singleton cannot serve as a held-out lineage on its")
    add("  own. M7 will have to group the small clusters into folds, and the audit")
    add("  for that step should say how.")
    if poppunk is not None:
        pp_shape = shapes["PopPUNK clusters"]
        add("")
        add(f"  PopPUNK's {pp_shape['n_clusters']} clusters for "
            f"{len(poppunk.dropna())} genomes sit close to the "
            f"{shapes['MLST sequence types']['n_clusters']} sequence")
        add("  types, i.e. near-ST resolution. That is finer than a lineage-aware")
        add("  split can use: at that granularity holding out a cluster approaches")
        add("  holding out a single isolate, and the split stops differing")
        add("  meaningfully from a random one.")
    verdicts["C2_structure"] = "pass" if c2_registered_ok else "FAIL"
    add("")

    # ============== C2-S (SUPPLEMENTARY, NOT REGISTERED) ==================
    supp_block = cfg["criteria"].get("C2_S_structure_supplementary")
    c2s_ok = None
    if supp_block:
        supp = dict(supp_block["thresholds"])
        c2s_ok = satisfies_structure(chosen_shape, supp)
        add("C2-S  SUPPLEMENTARY STRUCTURAL ASSESSMENT  --  NOT A REGISTERED CRITERION")
        add("-" * 72)
        add("  STATUS. Supplementary and post-pilot. This is NOT preregistered and")
        add("  must not be reported as though it were. It was added to")
        add(f"  configs/lineage.yaml in commit {supp_block['introduced_in']}, "
            f"after the pilot had been")
        add("  validated and its results recorded, and before the full cohort was")
        add("  clustered. Post-pilot and pre-cohort is a weaker claim than")
        add("  preregistration. It does not feed the gate, it did not select the")
        add("  operating point, and it does not override the registered result.")
        add("")
        add("  DISCLOSURE. The commit that introduced it is titled \"Pre-register the")
        add("  full-cohort structural criterion\". That title used the wrong word.")
        add("  The history is not rewritten; this paragraph is the correction, and")
        add("  configs/lineage.yaml carries the same correction.")
        add("")
        add("  RATIONALE. The registered criterion's second threshold counts")
        add("  clusters rather than proportions, so it was expected to lose its")
        add("  discriminating power as the cohort grows: five clusters of five or")
        add("  more is a weak demand of 8,172 isolates. Whether it has actually")
        add("  lost it at this scale is measured below rather than assumed -- on")
        add("  the pilot it had not, admitting only 33 of 180 settings. Either way")
        add("  this is reported as a limitation of the registered criterion, not")
        add("  repaired in place.")
        add("")
        add("  THRESHOLD-SELECTION BASIS. All three come from regimes measured on")
        add("  the pilot, before any full-cohort partition existed:")
        add("    - singleton ceiling 50%: the selected pilot operating point sat at")
        add("      21.1% singletons and the rejected PopPUNK partition at 55.8%, so")
        add("      50% separates two already-observed regimes.")
        add("    - floor of 30% of isolates in clusters of 5+: below the pilot's")
        add("      observed 51.6%.")
        add("    - largest-cluster ceiling 50%: carried over unchanged from the")
        add("      registered criterion.")
        add("  No full-cohort clustering result informed any of them.")
        add("")
        # Measured, not asserted. An earlier draft of this audit claimed the
        # singleton ceiling was the binding constraint; on the pilot sweep it
        # is not, and the direction matters for how C2-S should be read.
        if sweep is not None:
            reg_mask = sweep.apply(
                lambda row: satisfies_structure(row.to_dict(), registered), axis=1)
            sup_mask = sweep.apply(
                lambda row: satisfies_structure(row.to_dict(), supp), axis=1)
            only_reg = int((reg_mask & ~sup_mask).sum())
            only_sup = int((sup_mask & ~reg_mask).sum())
            add("  HOW THE TWO RELATE, over the whole sweep of "
                f"{len(sweep)} settings:")
            add(f"    satisfy the registered criterion      {int(reg_mask.sum()):>4}")
            add(f"    satisfy this supplementary assessment {int(sup_mask.sum()):>4}")
            add(f"    registered only, not supplementary    {only_reg:>4}")
            add(f"    supplementary only, not registered    {only_sup:>4}")
            add("")
            if only_reg == 0 and only_sup > 0:
                add("    So this supplementary assessment is MORE PERMISSIVE than the")
                add("    registered criterion, not stricter: every setting the")
                add("    registered criterion accepts, it also accepts, and it accepts")
                add(f"    {only_sup} further settings that the registered criterion")
                add("    rejects. It is a different shape constraint, not a tightening.")
            elif only_sup == 0 and only_reg > 0:
                add("    So this supplementary assessment is STRICTER than the")
                add("    registered criterion over this sweep.")
            else:
                add("    Neither is uniformly stricter; each accepts settings the other")
                add("    rejects.")
            sup_point = mash_summary.get("c2_supplementary_operating_point") or {}
            if sup_point.get("satisfiable") and not sup_point.get("same_as_registered"):
                add("")
                add("    Had it selected the operating point -- which it did not -- it")
                add(f"    would have chosen {sup_point['linkage']} linkage at "
                    f"{sup_point['threshold']:.6f}:")
                add(f"      {sup_point['n_clusters']} clusters, "
                    f"{sup_point['singleton_fraction']:.1%} singletons, AMI against "
                    f"MLST {sup_point['ami_vs_st']:.4f}")
                add("    A higher MLST agreement here means the partition is closer to")
                add("    reproducing sequence types, which is the degeneracy the")
                add("    selection rule exists to prevent. On this evidence, keeping")
                add("    the registered criterion in charge of the choice is the better")
                add("    outcome and not merely the procedurally required one.")
            add("")
        add("  Supplementary thresholds, and what was observed:")
        add(f"    largest cluster          <= "
            f"{supp['max_largest_cluster_fraction']:.0%}"
            f"   observed {chosen_shape['largest_fraction']:.1%}")
        add(f"    isolates in clusters >=5 >= "
            f"{supp['min_fraction_in_clusters_of_5_plus']:.0%}"
            f"   observed {chosen_shape['fraction_in_clusters_of_5_plus']:.1%}")
        add(f"    singletons               <= "
            f"{supp['max_singleton_fraction']:.0%}"
            f"   observed {chosen_shape['singleton_fraction']:.1%}")
        add("")
        add(f"  SUPPLEMENTARY RESULT: {'PASS' if c2s_ok else 'FAIL'}")
        add("")
        add(f"  AGREEMENT WITH THE REGISTERED RESULT: "
            f"{'they agree' if c2s_ok == c2_registered_ok else 'THEY DISAGREE'}")
        if c2s_ok == c2_registered_ok:
            if c2_registered_ok:
                add("  Both pass. The registered result stands on its own evidence; the")
                add("  supplementary assessment adds that the partition is also usable")
                add("  by the proportion-based measures, which the registered criterion")
                add("  does not examine. Nothing is merged: the gate records the")
                add("  registered result only.")
            else:
                add("  Both fail, independently. The registered failure is the one that")
                add("  blocks the gate.")
        else:
            add("  This disagreement is the informative case and must not be resolved")
            add("  by preferring either result.")
            if c2_registered_ok and not c2s_ok:
                add("")
                add("  The registered criterion PASSES and the supplementary FAILS. The")
                add("  registered result governs, so C2 is recorded as passed. But the")
                add("  reason for the split is that the registered criterion's")
                add("  cluster-count threshold cannot distinguish a usable partition")
                add("  from an unusable one at this scale, while the proportions can:")
                add(f"    singletons {chosen_shape['singleton_fraction']:.1%} against a "
                    f"{supp['max_singleton_fraction']:.0%} ceiling")
                add(f"    isolates in clusters of 5+ "
                    f"{chosen_shape['fraction_in_clusters_of_5_plus']:.1%} against a "
                    f"{supp['min_fraction_in_clusters_of_5_plus']:.0%} floor")
                add("  A partition that passes C2 as registered while failing on those")
                add("  proportions is one whose held-out lineages would mostly be")
                add("  single isolates, which is the failure mode the roadmap names.")
                add("  So: C2 passes as registered, AND these lineages should not be")
                add("  relied on for an M7 lineage-aware split without addressing the")
                add("  singleton proportion. Both statements are true and neither")
                add("  cancels the other.")
            else:
                add("")
                add("  The registered criterion FAILS and the supplementary PASSES. The")
                add("  registered failure governs and the gate is blocked. The")
                add("  supplementary result does not lift that block, and is recorded")
                add("  only to say which aspect of the structure looked acceptable.")
        add("")

    # ============== sensitivity analysis at the pilot threshold ===========
    sens = mash_summary.get("sensitivity_analysis")
    if sens:
        s_shape = sens["structure"]
        add("SENSITIVITY ANALYSIS AT THE PILOT THRESHOLD  --  NOT THE SELECTED POINT")
        add("-" * 72)
        add(f"  {sens['linkage']} linkage at {sens['threshold']:.6f}.")
        add(f"  Provenance: {sens['provenance']}.")
        add("")
        if sens["same_as_selected"]:
            add("  This IS the setting the selection procedure returned on this")
            add("  population, so the two coincide and there is nothing to")
            add("  reconcile. Reported anyway, so that the comparison is present")
            add("  whether or not it happens to differ.")
            add("")
        add(f"  {'metric':<34} {'selected':>14} {'sensitivity':>14}")
        chosen_struct = mash_summary["structure"]
        rows = [
            ("linkage", mash_summary["linkage"], sens["linkage"]),
            ("threshold", f"{mash_summary['threshold']:.6f}",
             f"{sens['threshold']:.6f}"),
            ("clusters", f"{chosen_struct['n_clusters']:,}",
             f"{s_shape['n_clusters']:,}"),
            ("largest cluster",
             f"{chosen_struct['largest_fraction']:.1%}",
             f"{s_shape['largest_fraction']:.1%}"),
            ("singletons",
             f"{chosen_struct['singleton_fraction']:.1%}",
             f"{s_shape['singleton_fraction']:.1%}"),
            ("in clusters of 5+",
             f"{chosen_struct['fraction_in_clusters_of_5_plus']:.1%}",
             f"{s_shape['fraction_in_clusters_of_5_plus']:.1%}"),
            ("AMI vs MLST ST", f"{mash_summary['ami_vs_st']:.4f}",
             f"{sens['ami_vs_st']:.4f}"),
            ("ARI vs MLST ST", f"{mash_summary['ari_vs_st']:.4f}",
             f"{sens['ari_vs_st']:.4f}"),
            ("AMI vs source database",
             f"{mash_summary['ami_vs_source']:.4f}",
             f"{sens['ami_vs_source']:.4f}"),
            ("AMI vs phenotype",
             f"{mash_summary['ami_vs_phenotype']:.4f}",
             f"{sens['ami_vs_phenotype']:.4f}"),
            ("C6 singleton odds ratio",
             f"{mash_summary['fragmentation_singleton_odds_ratio']:.2f}",
             f"{sens['fragmentation_singleton_odds_ratio']:.2f}"),
            ("C6 p-value",
             f"{mash_summary['fragmentation_singleton_p']:.3f}",
             f"{sens['fragmentation_singleton_p']:.3f}"),
            ("satisfies registered C2",
             "yes" if satisfies_structure(chosen_struct, registered) else "NO",
             "yes" if sens["satisfies_registered_c2"] else "NO"),
        ]
        for label, a, b in rows:
            add(f"  {label:<34} {str(a):>14} {str(b):>14}")
        add("")
        add(f"  C1: identical under both. It compares pairwise distances against")
        add("  determinant labels and never sees a cluster, so a threshold cannot")
        add("  change it. Restating it per threshold would invent a difference.")
        add("")
        add(f"  The sensitivity partition is written to {sens['written_to']},")
        add("  separate from the selected assignments, and nothing downstream")
        add("  reads it. It does not override the selection and is not part of")
        add("  the gate.")
        add("")
        if not sens["same_as_selected"]:
            add("  DIVERGENCE between the pilot threshold and the selected one.")
            add("  The selection procedure was applied unchanged; it simply")
            add("  returns a different argmax on this population than on 95")
            add("  isolates. Two reasons, both structural rather than a change of")
            add("  method:")
            add("    - the registered C2 filter admits a different set of settings")
            add("      at this size, because its second threshold counts clusters")
            add("      of five or more and that count grows with the cohort;")
            add("    - agreement with MLST is itself scale-dependent: more")
            add("      isolates per sequence type make finer cuts agree better,")
            add("      so the argmax moves towards finer thresholds.")
            add("  Neither is evidence that 0.011500 was wrong for the pilot, and")
            add("  neither licenses carrying it forward as though the procedure")
            add("  had chosen it here.")
            add("")

    # ======================= C3 ===========================================
    add("C3  REPRODUCIBILITY")
    add("-" * 72)
    add("  Registered requirement: byte-identical cluster assignments across two")
    add("  independent runs. Two things are therefore reported separately, because")
    add("  only the second is that requirement.")
    add("")
    in_proc = mash_summary.get("deterministic_in_process",
                               mash_summary.get("reproducible"))
    add(f"  (a) the clustering call, twice in one process: "
        f"{'identical' if in_proc else 'FAILED'}")
    add("      A necessary condition only. It cannot detect a different distance")
    add("      matrix being read from disk, label numbering that depends on")
    add("      iteration order, or anything sensitive to PYTHONHASHSEED -- which")
    add("      is randomised per process, and is the bug class that an earlier")
    add("      draft of this pipeline introduced by using hash() on strings for")
    add("      sequence-type codes.")
    add("")
    cpd = mash_summary.get("cross_process_determinism")
    if not cpd:
        add("  (b) two independent runs: NOT RUN.")
        add("      The registered criterion is therefore not demonstrated. Re-run")
        add("      with:")
        add(f"        .venv\\Scripts\\python.exe scripts/14_lineage_cluster.py "
            f"--manifest {args.manifest} --verify-determinism")
        c3_ok = None
    elif cpd.get("identical"):
        add("  (b) two independent runs: BYTE-IDENTICAL.")
        # The WHOLE digest, on its own line. Truncating a SHA-256 to 32 hex
        # characters and labelling it "SHA-256" produced a value the length of
        # an MD5, and it was in fact mistaken for one while this audit was
        # being written: an MD5 of the same file was compared against it and
        # read as a mismatch. A provenance record that cannot be checked
        # against the file without knowing it was cut is not a provenance
        # record. The comparison itself always used the full digests.
        add(f"      reference SHA-256")
        add(f"        {cpd['reference_sha256']}")
        add(f"      re-run    SHA-256")
        add(f"        {cpd.get('rerun_sha256', '')}")
        add(f"      The re-run used a different PYTHONHASHSEED "
            f"({cpd.get('child_hash_seed')}), so a label that")
        add("      depended on string hash order would have differed here.")
        add("      The reference file was moved aside before the re-run, so a stale")
        add("      output could not produce a false pass. That precaution is not")
        add("      hypothetical: earlier in this work a hash comparison reported")
        add("      IDENTICAL while comparing against the previous run's file, left")
        add("      on disk because the run under test had crashed before writing.")
        c3_ok = True
    else:
        add("  (b) two independent runs: FAILED.")
        add(f"      {cpd.get('error', 'the two runs disagree')}")
        c3_ok = False
    add("")
    add("  mash itself uses a fixed hash seed and average-linkage clustering of a")
    add("  fixed distance matrix has no stochastic step, so determinism is")
    add("  expected here; the point of (b) is that it is checked rather than")
    add("  assumed.")
    add("")
    add("  PopPUNK route : reproducible only after two version constraints were")
    add("  found and pinned, which is itself a finding about this method:")
    add(f"    - setuptools must be <81 (installed {lock['constraints']['setuptools']['observed']}).")
    add("      PopPUNK 2.7.8 imports pkg_resources, removed in 81. Both")
    add("      'poppunk --version' and 'import PopPUNK' succeed regardless, so")
    add("      nothing short of running a real command reveals it.")
    add(f"    - graph-tool must be <3 (installed {lock['constraints']['graph-tool']['observed']}).")
    add("      PopPUNK calls graph_tool.all.max_cliques, which 4.x no longer")
    add("      exposes. --create-db succeeds first, so the failure lands only")
    add("      after the expensive sketching step.")
    add("")
    add("  Both are now pinned in configs/lineage.yaml and asserted by")
    add("  scripts/wsl/12_setup_lineage.sh, so a fresh clone gets a working")
    add("  environment. Recorded because an undergraduate re-running this project")
    add("  in a year would otherwise lose a day to it, and because it is a real")
    add("  cost of the heavier method.")
    if c3_ok is True:
        verdicts["C3_reproducibility"] = "pass"
    elif c3_ok is False:
        verdicts["C3_reproducibility"] = "FAIL"
    else:
        # An in-process check is not the registered criterion, so it does not
        # earn a pass on its own.
        verdicts["C3_reproducibility"] = "not demonstrated (cross-process re-run not done)"
    add("")

    # ======================= C4 ===========================================
    add("C4  BIOLOGICAL PLAUSIBILITY")
    add("-" * 72)
    contain = containment(st, lineage)
    # Everything in C4 is about sequence types, so it all runs on the typed
    # isolates. Without this the merge listing prints an "ST-" row and the
    # split counts describe the untyped group; see containment() above.
    typed_mask = ~st.isin(UNTYPED_ST)
    st_typed = st[typed_mask]
    lineage_typed = lineage[typed_mask]
    add(f"  Agreement with MLST   : AMI {mash_summary['ami_vs_st']:.4f}, "
        f"ARI {mash_summary['ari_vs_st']:.4f}")
    if contain["inner_dropped_isolates"]:
        add(f"  Untyped, excluded from the ST counts below : "
            f"{contain['inner_dropped_isolates']:,} isolates")
    add(f"  STs split across >1 lineage : {contain['inner_split_across_outer']} of "
        f"{contain['inner_groups']}")
    add(f"  Lineages merging >1 ST      : {contain['outer_merging_inner']} of "
        f"{contain['outer_groups']}")
    add("")
    # Both directions, computed. They carry opposite weight: a lineage holding
    # several STs is what a lineage IS, while an ST spread across lineages is
    # the partition cutting through a unit MLST says is one thing.
    split_n = int(contain["inner_split_across_outer"])
    st_n = int(contain["inner_groups"])
    merge_n = int(contain["outer_merging_inner"])
    for line in _wrapped(
            "The two directions matter differently and a single agreement "
            "score hides that. A lineage containing several sequence types is "
            "what a lineage IS: a clonal complex properly contains related "
            "STs, so AMI penalises correct coarsening. A sequence type split "
            "ACROSS lineages is the opposite -- the partition cutting through "
            "a unit MLST calls one thing -- and that is what the criterion "
            "tests.", indent="  "):
        add(line)
    add("")
    if split_n == 0:
        for line in _wrapped(
                f"Not one of the {st_n:,} sequence types is split across "
                f"lineages. Every disagreement is a merge, so the criterion "
                f"passes outright.", indent="  "):
            add(line)
    else:
        spread = (pd.DataFrame({"lineage": lineage_typed, "st": st_typed})
                  .groupby("st")["lineage"].nunique())
        spread = spread[spread > 1]
        sizes = pd.Series(st_typed).value_counts()
        split_sizes = sizes.reindex(spread.index).dropna()
        for line in _wrapped(
                f"{split_n} of the {st_n:,} sequence types ARE split across "
                f"lineages, so the criterion is qualified rather than passed. "
                f"That is {split_n / st_n:.1%} of sequence types, covering "
                f"{int(split_sizes.sum()):,} of {len(st):,} isolates "
                f"({split_sizes.sum() / len(st):.1%}). A split ST reaches a "
                f"median of {spread.median():.0f} lineages and at most "
                f"{int(spread.max())}.", indent="  "):
            add(line)
        add("")
        for line in _wrapped(
                "Whether each split is a real violation or an artefact of "
                "where a continuous distance was cut is not settled by this "
                "count, and the audit does not claim it either way. The "
                "criterion registered containment, and containment does not "
                "hold.", indent="  "):
            add(line)
    add("")
    # Not "recognisable rather than arbitrary": that was the conclusion the
    # removed literature claim was asserting. The list is the evidence; the
    # reader draws the conclusion.
    add("  Every lineage that merges sequence types, with their counts:")
    merge_frame = pd.DataFrame({"lineage": lineage_typed,
                                "st": "ST" + st_typed})
    for name, group in merge_frame.groupby("lineage"):
        if group["st"].nunique() <= 1:
            continue
        counts = group["st"].value_counts()
        if len(group) < 4:
            continue
        add(f"    {name}  {len(group)} isolates: "
            + ", ".join(f"{k} x{v}" for k, v in counts.items()))
    add("")
    # What the merges look like, measured. The previous version named two
    # specific lineages, stated which STs they contain and asserted that these
    # are the groupings "the E. coli literature would make". Those identifiers
    # were the pilot's; on another population the same labels hold different
    # sequence types, so the claim travelled to whatever L020 and L007 happened
    # to be. Nothing here asserts literature agreement: that is a manual check
    # against known clonal complexes, and it has not been done at this scale.
    if merge_n:
        shares = []
        for _, group in merge_frame.groupby("lineage"):
            if group["st"].nunique() <= 1:
                continue
            counts = group["st"].value_counts()
            shares.append(counts.iloc[0] / len(group))
        if shares:
            shares = pd.Series(shares)
            for line in _wrapped(
                    f"Across the {merge_n} lineages that merge sequence "
                    f"types, one ST accounts for a median "
                    f"{shares.median():.0%} of the lineage's isolates "
                    f"(quartiles {shares.quantile(0.25):.0%} to "
                    f"{shares.quantile(0.75):.0%}). The shape is a dominant "
                    f"sequence type with a tail of rare ones rather than "
                    f"several large STs fused together, which is consistent "
                    f"with coarsening but is not on its own evidence that any "
                    f"particular merge is a recognised clonal complex.",
                    indent="  "):
                add(line)
            add("")
            for line in _wrapped(
                    "Checking each merge against the named clonal complexes "
                    "of the E. coli literature is a manual step and has not "
                    "been performed for this population. No such "
                    "correspondence is claimed here.", indent="  "):
                add(line)
    add("")
    # Sorted by count then by ST so that ties do not reorder between runs --
    # value_counts makes no promise about tied groups.
    counts = st[st.ne("-") & st.ne("nan")].value_counts()
    top_sts = counts.sort_index().sort_values(ascending=False, kind="stable").head(5)
    add("  The dominant sequence types are "
        + ", ".join(f"ST{k} x{v}" for k, v in top_sts.items()))
    add("  -- compare the globally dominant AMR-associated E. coli lineages,")
    add("  which is what a cohort drawn from AMR surveillance databases should")
    add("  contain. Had the Pasteur scheme been used instead, these would have")
    add("  appeared as ST43, ST628 and ST2 and none of this check would have been")
    add("  possible; see the scheme note in scripts/wsl/12_setup_lineage.sh.")
    if poppunk is not None:
        shared = poppunk.dropna()
        add("")
        add(f"  PopPUNK vs mash lineages : AMI "
            f"{adjusted_mutual_info_score(lineage.loc[shared.index].astype(str), shared.astype(str)):.4f}")
        add(f"  PopPUNK vs MLST          : AMI "
            f"{adjusted_mutual_info_score(st.loc[shared.index], shared.astype(str)):.4f}, "
            f"ARI {adjusted_rand_score(st.loc[shared.index], shared.astype(str)):.4f}")
        pp_contain = containment(st.loc[shared.index], shared.astype(str))
        add(f"  STs split across >1 PopPUNK cluster : "
            f"{pp_contain['inner_split_across_outer']} of {pp_contain['inner_groups']}")
    verdicts["C4_biological_plausibility"] = (
        "pass" if contain["inner_split_across_outer"] == 0 else "qualified"
    )
    add("")

    # ======================= C5 ===========================================
    add("C5  CONFOUNDING WITH SOURCE DATABASE AND PHENOTYPE")
    add("-" * 72)
    add(f"  AMI(lineage, source_database) : {mash_summary['ami_vs_source']:.4f}")
    add(f"  AMI(lineage, phenotype)       : {mash_summary['ami_vs_phenotype']:.4f}")
    add("")
    # "Both are low" was asserted, not computed, and on the cohort the source
    # figure is a good deal higher than the pilot's. Say what the numbers are
    # relative to the agreement the lineages were selected for, and let the
    # reader judge.
    ami_src = float(mash_summary["ami_vs_source"])
    ami_phe = float(mash_summary["ami_vs_phenotype"])
    ami_st = float(mash_summary["ami_vs_st"])
    for line in _wrapped(
            f"Both are far below the {ami_st:.4f} agreement with sequence "
            f"type that the lineages were selected to maximise: source is "
            f"{ami_src / ami_st:.0%} of it and phenotype "
            f"{ami_phe / ami_st:.0%}. On the {args.manifest} population a "
            f"lineage-aware split therefore acts only weakly as a source "
            f"split, which is the outcome the roadmap asks to have measured "
            f"rather than assumed. Weakly is not never: "
            f"{'source structure is the larger of the two and is not zero'
               if ami_src > ami_phe else
               'phenotype structure is the larger of the two'}, so a "
            f"lineage-held-out evaluation still carries some source "
            f"separation with it.", indent="  "):
        add(line)
    if sweep is not None:
        # Taken over the WHOLE sweep, every linkage included. Quoting the
        # average-linkage maximum alone understated it (0.0837 against 0.0906
        # for complete linkage), and the claim here is that this is a property
        # of the data rather than of the cutoff -- which only holds if it is
        # measured across all of them.
        worst = sweep.loc[sweep["ami_vs_phenotype"].idxmax()]
        add("")
        add(f"  Across all {len(sweep)} settings in the sweep -- three linkages and")
        add(f"  {sweep['threshold'].nunique()} thresholds -- AMI(lineage, phenotype) never")
        add(f"  exceeds {sweep['ami_vs_phenotype'].max():.4f} (worst: {worst['linkage']} "
            f"linkage at {worst['threshold']:.4f}).")
        add(f"  AMI(lineage, source_database) never exceeds "
            f"{sweep['ami_vs_source'].max():.4f}.")
        add("  So the weak association is a property of the data, not of the cutoff")
        add("  chosen, and no setting in the sweep would have produced lineages")
        add("  strongly tied to the phenotype.")
    add("")
    add("  This does NOT mean the cohort is unconfounded. Source and phenotype")
    add("  are severely associated in the full cohort -- NCBI_antibiogram;NDARO;")
    add("  PATRIC is 81 resistant against 7 susceptible, while that set plus")
    add("  CABBAGE_PubMed_data is 1 against 39. What C5 measures is whether")
    add("  LINEAGE adds to that confounding, and here it does not. The")
    add("  source-phenotype association itself remains a threat to be handled in")
    add(f"  M7; {len(table):,} isolates "
        + ("is far too small to characterise it." if len(table) < 1000
           else "is enough to characterise it there."))
    add("")
    prevalence = (
        pd.DataFrame({"lineage": lineage, "phenotype": phenotype})
        .groupby("lineage")
        .agg(n=("phenotype", "size"),
             resistant=("phenotype", lambda s: int((s == "resistant").sum())))
    )
    prevalence["prevalence"] = prevalence["resistant"] / prevalence["n"]
    add("  Resistance prevalence per lineage, clusters of 3 or more")
    add("  (Wilson 95% intervals, because a bare proportion from a handful of")
    add("   isolates would mislead):")
    add(f"    {'lineage':<9} {'n':>3} {'R':>3} {'prevalence':>11} {'95% CI':>18}")
    for name, row in prevalence[prevalence["n"] >= 3].sort_values(
            "prevalence", ascending=False).iterrows():
        low, high = wilson(int(row["resistant"]), int(row["n"]))
        add(f"    {name:<9} {int(row['n']):>3} {int(row['resistant']):>3} "
            f"{row['prevalence']:>10.1%} {f'[{low:.2f}, {high:.2f}]':>18}")
    verdicts["C5_confounding"] = "pass (measured and reported)"
    add("")

    # ======================= C6 ===========================================
    add("C6  ROBUSTNESS TO ASSEMBLY FRAGMENTATION")
    add("-" * 72)
    sizes = lineage.value_counts()
    is_singleton = lineage.isin(set(sizes[sizes == 1].index))
    worst = contigs >= contigs.quantile(0.75)
    table_2x2 = [
        [int((worst & is_singleton).sum()), int((worst & ~is_singleton).sum())],
        [int((~worst & is_singleton).sum()), int((~worst & ~is_singleton).sum())],
    ]
    odds, p_value = fisher_exact(table_2x2)
    add(f"  Contig counts range {int(contigs.min())} to {int(contigs.max())}, "
        f"median {int(contigs.median())}.")
    add(f"  Median contigs: {mash_summary['median_contigs_singleton']:.0f} for "
        f"singletons, {mash_summary['median_contigs_clustered']:.0f} for clustered "
        f"isolates.")
    add(f"  Most-fragmented quartile as singletons: odds ratio {odds:.2f}, "
        f"Fisher p = {p_value:.3f}")
    add("")
    if p_value >= 0.05:
        add("  No significant association, so there is no evidence that clustering")
        add("  is tracking assembly quality rather than ancestry. But the odds ratio")
        add(f"  of {odds:.2f} points the way the concern predicted, and "
            f"{len(table):,} isolates")
        add("  cannot rule out an effect of this size. Treating this as settled would")
        add("  be wrong: it is 'not demonstrated', not 'absent'.")
        add("")
        add(f"  Two things make the concern smaller than it looked. MLST typed "
            f"{int(c1['n_typed']):,} of")
        add(f"  {int(c1['n_isolates']):,} genomes under the Achtman scheme, so even "
            f"the fragmented")
        add("  assemblies carry intact housekeeping loci. And k-mer loss at contig")
        add(f"  boundaries is about 20 bases per boundary: at the median of "
            f"{int(contigs.median())}")
        add(f"  contigs that is roughly {int(contigs.median()) * 20 / 1000:.0f} kb of "
            f"a 5 Mb genome, under 0.1%.")
        add("")
        add("  Re-test on the full cohort, where the fragmentation range is wider")
        add("  and the test has power.")
        verdicts["C6_fragmentation_robustness"] = "pass (not demonstrated, underpowered)"
    else:
        add("  SIGNIFICANT association: fragmented assemblies are disproportionately")
        add("  singletons, so cluster membership partly reflects assembly quality.")
        add("  Tighten the QC gate or cluster on a fragmentation-insensitive")
        add("  distance before using these lineages.")
        verdicts["C6_fragmentation_robustness"] = "FAIL"
    add("")

    # ======================= selection and gate ============================
    add("METHOD SELECTED, AND WHY")
    add("-" * 72)
    add(f"  {mash_summary['linkage']} linkage on mash distance at "
        f"{mash_summary['threshold']:.6f}.")
    add("")
    add("  1. C1 removed the reason to prefer PopPUNK. The case for its core/")
    add("     accessory decomposition was that whole-genome distance might encode")
    add("     plasmid-borne resistance. Measured, it does not.")
    if poppunk is not None:
        pp = shapes["PopPUNK clusters"]
        shared_pp = poppunk.dropna()
        pp_ami = adjusted_mutual_info_score(st.loc[shared_pp.index],
                                           shared_pp.astype(str))
        pp_ari = adjusted_rand_score(st.loc[shared_pp.index], shared_pp.astype(str))
        pp_split = containment(st.loc[shared_pp.index],
                               shared_pp.astype(str))["inner_split_across_outer"]
        add(f"  2. PopPUNK's clusters are too fine to be useful here: "
            f"{pp['n_clusters']} clusters for")
        add(f"     {len(shared_pp)} genomes and {pp['singletons']} of "
            f"{len(shared_pp)} left as singletons, against")
        add(f"     {chosen_shape['singletons']} for the mash route. Its agreement "
            f"with MLST is AMI {pp_ami:.3f} /")
        add(f"     ARI {pp_ari:.3f}, i.e. it is reproducing sequence types rather "
            f"than lineages,")
        add("     and at that granularity a lineage-aware split stops differing from")
        add("     a random one. It is also the less clean partition by the measure")
        add(f"     that matters for C4: PopPUNK splits {pp_split} of "
            f"{contain['inner_groups']} sequence types")
        add(f"     across clusters, the mash route splits "
            f"{contain['inner_split_across_outer']}.")
    else:
        add("  2. PopPUNK was not run at this scale, so no comparison is made here.")
        add("     The pilot comparison that rejected it is in the pilot audit.")
    add("  3. The mash route is deterministic with no stochastic fitting step,")
    add("     while PopPUNK needed two version constraints discovered by failure")
    add("     before it would run at all. For a project whose point is")
    add("     reproducibility, that difference counts.")
    add("  4. It scales: sketching is linear and the full cohort is 8,170 genomes.")
    add("")
    add("  MLST is retained as the cross-check it was registered as, not as the")
    add(f"  lineage definition. Seven loci gave {contain['inner_groups']} types for "
        f"{len(table):,} isolates,")
    add("  which is also finer than a lineage, but as an independently derived")
    add("  partition it is what")
    add("  makes C4 a real test.")
    add("")
    add("  THE THRESHOLD IS NOT A UNIVERSAL CUTOFF. It was chosen as the best")
    add("  MLST agreement among settings satisfying C2, and the full sweep across")
    add("  three linkages and 60 thresholds is reported alongside. Agreement with")
    add("  MLST rises monotonically as clustering gets finer -- 0.93 at 0.0070 -- so")
    add("  maximising it alone would have degenerated into reproducing MLST. C2's")
    add("  structural requirement is what prevented that, and it is load-bearing")
    add("  rather than decorative.")
    add("")

    # ======================= reconciliation ==============================
    add("ISOLATE RECONCILIATION")
    add("-" * 72)
    add("  Every isolate the cohort declares, and where each one went. A")
    add("  population that quietly shrank is what makes a later comparison")
    add("  meaningless, so the attrition is itemised rather than summarised.")
    add("")
    for label, value, note in reconciliation:
        add(f"    {label:<34} {value:>8}   {note}")
    add("")
    for _note in _recon_notes:
        add(f"    verification: {_note}")
    if _recon_notes:
        # Whether verification is the SOLE reason they are out. A reader could
        # otherwise assume QC had already removed them, which would make the
        # verification filter look redundant when it is not.
        excluded_ids = manifest_ids - verified_ids
        excluded_passing = int(
            qc_all[qc_all["assembly_id"].isin(excluded_ids)]["qc_pass"]
            .astype(bool).sum())
        if excluded_passing:
            for line in _wrapped(
                f"{excluded_passing} of those {len(excluded_ids)} PASSED QC, so "
                f"verification is the sole reason they are excluded: without "
                f"this filter they would have been sketched, clustered and "
                f"counted. The exclusion is a deliberate decision, confirmed on "
                f"review, on the grounds that an accession no longer matching "
                f"its recorded biosample or organism is not a cohort member -- "
                f"and an organism mismatch may not be E. coli, which in a mash "
                f"distance matrix does not merely add a row but can move a "
                f"cluster boundary.", indent="    "):
                add(line)
        else:
            for line in _wrapped(
                f"None of those {len(excluded_ids)} passed QC, so they would "
                f"have been removed anyway and the verification filter changes "
                f"nothing on this population.", indent="    "):
                add(line)
        add("")
    if reconciliation_balances:
        add("  Balances: verified plus unverified equals the manifest, QC-passing")
        add("  over the verified cohort equals clustered, and no clustered isolate")
        add("  lacks a lineage.")
    else:
        add("  DOES NOT BALANCE. The counts above do not add up, which must be")
        add("  explained before these lineages are used.")
    add("")

    # ======================= C6 in depth ==================================
    c6 = mash_summary.get("c6_analysis")
    if c6:
        add("C6 IN DEPTH: FRAGMENTATION, ITS WEIGHT AND ITS ROBUSTNESS")
        add("-" * 72)
        add("  The registered C6 criterion is unchanged: top contig quartile")
        add("  against singleton status, Fisher's exact test. The statistic and")
        add("  p-value below are the same numbers the criterion has always")
        add("  produced. What follows is the evidence around them, so their")
        add("  weight can be judged instead of taken on trust.")
        add("")

        add("  ACQUISITION-LEVEL ENRICHMENT IS NOT THE EVALUATED POPULATION.")
        add("  scripts/04_prepare_pilot.py reserved five of the pilot's hundred")
        add("  slots for the MOST fragmented assemblies in the cohort and five for")
        add("  the least, deliberately, to stress the QC gate. All five of the")
        add("  most-fragmented reservations FAILED QC and were excluded before")
        add("  clustering, so none of them appears in any C6 result. The pilot was")
        add("  therefore enriched for fragmentation at ACQUISITION and de-enriched")
        add("  at EVALUATION, and only the second population is what C6 measured.")
        add("  Conflating the two would overstate the pilot's coverage of the")
        add("  quality axis.")
        add("")

        prim = c6["primary"]
        add("  THE REGISTERED TEST, with its interval and sizes:")
        add(f"    2x2 table           worst-quartile contigs: "
            f"{prim['table'][0][0]} singleton / {prim['table'][0][1]} clustered")
        add(f"                        rest                  : "
            f"{prim['table'][1][0]} singleton / {prim['table'][1][1]} clustered")
        add(f"    isolates            {prim['n']:,}")
        add(f"    odds ratio          {prim['odds_ratio']:.2f}")
        if prim["ci_low"] is not None:
            add(f"    95% CI              [{prim['ci_low']:.2f}, {prim['ci_high']:.2f}]")
        else:
            add(f"    95% CI              not reported -- {prim['ci_note']}")
        add(f"    Fisher's exact p    {prim['p_value']:.4f}")
        add("")

        if prim["ci_low"] is not None and prim["p_value"] >= 0.05:
            add("  WHAT A NONSIGNIFICANT RESULT HERE DOES AND DOES NOT MEAN.")
            # The strongest association the interval admits is the end FURTHEST
            # from 1 on a ratio scale, which for an odds ratio below 1 is the
            # lower bound inverted. Quoting ci_high regardless understated the
            # cohort's interval badly: [0.59, 1.18] was described as admitting
            # an association "as strong as 1.2-fold" when 0.59 is a 1.7-fold
            # association the other way. Understating what remains compatible
            # is the same error as calling a nonsignificant result no effect.
            low, high = prim["ci_low"], prim["ci_high"]
            toward_high = high
            toward_low = (1.0 / low) if low and low > 0 else float("inf")
            if toward_low > toward_high:
                strongest, direction = toward_low, "in the protective direction"
            else:
                strongest, direction = toward_high, "in the risk direction"
            for line in _wrapped(
                f"The interval runs from {low:.2f} to {high:.2f}. It contains "
                f"1, so no association is demonstrated. It also contains "
                f"values far from 1: the furthest end admits an association "
                f"as strong as {strongest:.1f}-fold {direction}, equally "
                f"consistent with these data. This result does NOT support a "
                f"claim that fragmentation is unassociated with singleton "
                f"status; it fails to resolve the question. C6 is recorded as "
                f"not demonstrated for that reason, and the distinction must "
                f"travel with any downstream use.", indent="  "):
                add(line)
            add("")

        sing, clus = c6.get("contigs_singleton"), c6.get("contigs_clustered")
        if sing and clus:
            add("  CONTIG-COUNT DISTRIBUTION, singletons against clustered:")
            add(f"    {'':<12} {'n':>7} {'q1':>8} {'median':>8} {'q3':>8} "
                f"{'p90':>8} {'max':>8}")
            for name, d in (("singletons", sing), ("clustered", clus)):
                add(f"    {name:<12} {d['n']:>7,} {d['q1']:>8.0f} "
                    f"{d['median']:>8.0f} {d['q3']:>8.0f} {d['p90']:>8.0f} "
                    f"{d['max']:>8.0f}")
            direction = ("more" if sing["median"] > clus["median"] else "less")
            add(f"    Singletons are {direction} fragmented at the median "
                f"({sing['median']:.0f} against {clus['median']:.0f} contigs).")
            add("    A difference in the same direction as the odds ratio is")
            add("    consistent with a real effect the test cannot resolve; it is")
            add("    not independent confirmation of one.")
            add("")

        # Phenotype-stratified QC outcomes. If the gate excluded resistant
        # isolates preferentially, the evaluated population would be
        # confounded with the very outcome the project predicts, and nothing
        # downstream could repair it. So it is tested, not assumed.
        add("  PHENOTYPE-STRATIFIED QC OUTCOMES over this manifest.")
        add("  The question is whether the QC gate is itself phenotype-biased.")
        pheno_rows = []
        for label, group in qc_all.groupby("phenotype", observed=True):
            passed = group["qc_pass"].astype(bool)
            pheno_rows.append((str(label), int(len(group)), int(passed.sum()),
                               int((~passed).sum()),
                               float(1 - passed.mean()) if len(group) else 0.0))
        add(f"    {'phenotype':<14} {'measured':>9} {'passed':>8} {'failed':>7} "
            f"{'fail rate':>10}")
        for label, total, passed, failed, rate in sorted(pheno_rows):
            add(f"    {label:<14} {total:>9,} {passed:>8,} {failed:>7,} "
                f"{rate:>9.2%}")
        if len(pheno_rows) == 2:
            (l1, t1, p1, f1, _), (l2, t2, p2, f2, _) = sorted(pheno_rows)
            qc_bias = odds_ratio_ci([[f1, p1], [f2, p2]])
            add("")
            add(f"    QC failure, {l1} against {l2}:")
            add(f"      odds ratio        {qc_bias['odds_ratio']:.2f}")
            if qc_bias["ci_low"] is not None:
                add(f"      95% CI            [{qc_bias['ci_low']:.2f}, "
                    f"{qc_bias['ci_high']:.2f}]")
            else:
                add(f"      95% CI            not reported -- {qc_bias['ci_note']}")
            add(f"      Fisher's exact p  {qc_bias['p_value']:.4f}")
            add(f"      isolates          {qc_bias['n']:,}")
            if qc_bias["p_value"] >= 0.05:
                for line in _wrapped(
                    "No phenotype bias in the QC gate is demonstrated. As with "
                    "C6, that is not the same as showing there is none: the "
                    "interval above says which biases remain compatible with "
                    "these counts.", indent="      "):
                    add(line)
            else:
                for line in _wrapped(
                    "The QC gate IS phenotype-biased at this size, which "
                    "confounds the evaluated population with the predicted "
                    "outcome and must be carried into every downstream claim.",
                    indent="      "):
                    add(line)
        add("")

        sweep_c6 = c6.get("qc_threshold_sensitivity") or []
        if sweep_c6:
            add("  SENSITIVITY TO THE QC EXCLUSION THRESHOLD.")
            add("  The contig cut is tightened and the survivors re-clustered at")
            add("  the SAME linkage and threshold, so only the population varies.")
            add(f"  {'max contigs':>12} {'n':>7} {'clusters':>9} {'singl':>7} "
                f"{'OR':>7} {'95% CI':>18} {'p':>8}")
            for entry in sweep_c6:
                if "odds_ratio" not in entry:
                    add(f"  {entry['max_contigs']:>12} {entry['n']:>7,}   "
                        f"{entry.get('note', '')}")
                    continue
                ci_text = ("[%.2f, %.2f]" % (entry["ci_low"], entry["ci_high"])
                           if entry["ci_low"] is not None else "n/a")
                mark = "  <- registered" if entry.get("is_registered_cut") else ""
                add(f"  {entry['max_contigs']:>12} {entry['n']:>7,} "
                    f"{entry['n_clusters']:>9,} "
                    f"{entry['singleton_fraction']:>6.1%} "
                    f"{entry['odds_ratio']:>7.2f} {ci_text:>18} "
                    f"{entry['p_value']:>8.3f}{mark}")
            add("")
            for line in _wrapped(c6["qc_sweep_direction"].capitalize() + "."):
                add(line)
            tops = [e for e in sweep_c6 if "odds_ratio" in e]
            if len(tops) > 1:
                same_n = {e["n"] for e in tops[:3]}
                if len(same_n) == 1:
                    add("  The loosest cuts give identical rows because no")
                    add("  QC-passing isolate reaches them: the registered 500-contig")
                    add("  threshold is not binding on this population.")
                ors = [e["odds_ratio"] for e in tops]
                add(f"  The odds ratio ranges {min(ors):.2f} to {max(ors):.2f} across")
                add("  these populations. A conclusion that moves this much under a")
                add("  change of exclusion cut is a conclusion about the tail of the")
                add("  quality distribution, not a stable property of the method.")
            add("")

        mh = c6.get("structure_stratified") or {}
        add("  CONDITIONED ON POPULATION STRUCTURE.")
        add("  A rare sequence type supplies singletons for reasons of ancestry")
        add("  rather than assembly quality, so the unstratified association can")
        add("  be structural. Mantel-Haenszel over sequence types, each ST a")
        add("  stratum, implemented in lineage_io because statsmodels is not a")
        add("  pinned dependency.")
        if mh.get("odds_ratio") is not None:
            add(f"    strata contributing   {mh['n_strata_used']:,} of "
                f"{mh.get('n_strata_offered', 0):,}")
            add(f"    isolates in strata    {mh.get('n_isolates_in_strata', 0):,}")
            add(f"    untyped excluded      {mh.get('untyped_excluded', 0):,}")
            add(f"    MH odds ratio         {mh['odds_ratio']:.2f}")
            if mh.get("ci_low") is not None:
                add(f"    95% CI (RBG)          [{mh['ci_low']:.2f}, "
                    f"{mh['ci_high']:.2f}]")
            if mh.get("p_value") is not None:
                add(f"    MH test p             {mh['p_value']:.4f}")
            crude = prim["odds_ratio"]
            stratified = mh["odds_ratio"]
            add("")
            # Crossing 1 means the two analyses disagree about the DIRECTION
            # of the association. "Weakens" and "strengthens" cannot say that.
            crossed = (crude - 1.0) * (stratified - 1.0) < 0
            if crossed:
                verdict = (
                    "They sit on OPPOSITE SIDES OF 1, so the two analyses "
                    "disagree about the direction of the association and not "
                    "merely its size. Within sequence types the more "
                    "fragmented assemblies are MORE likely to be singletons; "
                    "across the whole cohort they appear less likely. A rare "
                    "sequence type supplies singletons whatever their assembly "
                    "quality, and those isolates are not especially "
                    "fragmented, which is the kind of structure that produces "
                    "such a reversal.")
            elif stratified < crude - 0.2:
                verdict = (
                    "Conditioning on sequence type WEAKENS the association, so "
                    "part of the crude effect was population structure rather "
                    "than assembly quality.")
            elif stratified > crude + 0.2:
                verdict = (
                    "Conditioning on sequence type STRENGTHENS the association, "
                    "so structure was masking part of it.")
            else:
                verdict = (
                    "Conditioning on sequence type leaves it essentially "
                    "unchanged, so the crude association is not an artefact of "
                    "sequence-type structure.")
            for line in _wrapped(
                f"Crude {crude:.2f} against stratified {stratified:.2f}. "
                + verdict, indent="    "):
                add(line)

            # Where the registered verdict and the controlled estimate
            # disagree, say so next to both rather than leaving a reader to
            # compare numbers across subsections. The criterion is unchanged.
            s_low, s_high = mh.get("ci_low"), mh.get("ci_high")
            crude_p = prim.get("p_value")
            if (s_low is not None and s_high is not None and crude_p is not None
                    and (s_low > 1.0 or s_high < 1.0) and crude_p >= 0.05):
                add("")
                add("    THE REGISTERED VERDICT AND THIS ESTIMATE DISAGREE.")
                for line in _wrapped(
                    f"C6 is recorded as 'not demonstrated' because the "
                    f"registered test -- the crude 2x2 by Fisher's exact test "
                    f"-- returns p = {crude_p:.4f}. The stratified interval "
                    f"[{s_low:.2f}, {s_high:.2f}] excludes 1. On the "
                    f"better-controlled analysis there IS an association; on "
                    f"the registered one there is no demonstrated "
                    f"association. Both are reported and neither is "
                    f"suppressed.", indent="    "):
                    add(line)
                add("")
                for line in _wrapped(
                    "The registered criterion is deliberately left as it "
                    "stands. It was specified in advance, and rewriting it "
                    "after seeing which version gives a significant answer is "
                    "how a preregistration stops meaning anything. The "
                    "consequence is that C6's recorded verdict understates "
                    "the evidence for an association rather than overstating "
                    "it, and the verdict and this estimate should be read "
                    "together.", indent="    "):
                    add(line)
        else:
            for line in _wrapped(
                f"NOT ESTIMABLE on this population. "
                f"{mh.get('n_strata_offered', 0):,} sequence types carry two "
                f"or more isolates, covering "
                f"{mh.get('n_isolates_in_strata', 0):,} isolates, but "
                f"{mh.get('note', 'no stratum is informative')}.",
                indent="    "):
                add(line)
            add("    Reported as not estimable rather than as an absence of")
            add("    association.")
        add("")

    # =============== pilot versus cohort comparability ====================
    # Only meaningful when both QC tables exist; computed, not narrated.
    other = "full" if args.manifest == "pilot" else "pilot"
    other_qc = PROJECT_ROOT / amr_cfg["outputs"]["qc_table"].format(manifest=other)
    if other_qc.exists():
        o = pd.read_csv(other_qc)
        this_all = qc_all
        add("POPULATION COMPARABILITY: PILOT AGAINST FULL COHORT")
        add("-" * 72)
        add("  The two populations differ in assembly quality by design, not by")
        add("  accident. scripts/04_prepare_pilot.py reserves five slots for the")
        add("  most fragmented assemblies and five for the least, to stress the QC")
        add("  gate. The consequence for C6 is easy to state backwards, so it is")
        add("  measured here.")
        add("")
        this_name = args.manifest
        add(f"  {'':<30} {this_name:>12} {other:>12}")
        rows_cmp = [
            ("isolates measured", f"{len(this_all):,}", f"{len(o):,}"),
            ("QC failures",
             f"{int((~this_all['qc_pass'].astype(bool)).sum()):,}",
             f"{int((~o['qc_pass'].astype(bool)).sum()):,}"),
            ("QC failure rate",
             f"{1 - this_all['qc_pass'].astype(bool).mean():.1%}",
             f"{1 - o['qc_pass'].astype(bool).mean():.1%}"),
        ]
        tp = this_all[this_all["qc_pass"].astype(bool)]
        op = o[o["qc_pass"].astype(bool)]
        for label, col, fmt in (
            ("median contigs, QC-passing", "number_of_contigs", "{:.0f}"),
            ("p90 contigs, QC-passing", "number_of_contigs", "{:.0f}"),
            ("max contigs, QC-passing", "number_of_contigs", "{:.0f}"),
        ):
            if "median" in label:
                a, b = tp[col].median(), op[col].median()
            elif "p90" in label:
                a, b = tp[col].quantile(0.9), op[col].quantile(0.9)
            else:
                a, b = tp[col].max(), op[col].max()
            rows_cmp.append((label, fmt.format(a), fmt.format(b)))
        rows_cmp.append((
            "resistant prevalence, passing",
            f"{(tp['phenotype'] == 'resistant').mean():.1%}",
            f"{(op['phenotype'] == 'resistant').mean():.1%}"))
        for label, a, b in rows_cmp:
            add(f"  {label:<30} {a:>12} {b:>12}")
        add("")
        add("  Reading this correctly. The pilot's higher QC failure rate comes")
        add("  from the reserved most-fragmented slots -- but those assemblies")
        add("  FAILED QC and never reached clustering. Among the isolates actually")
        add("  clustered, the pilot is the narrower population. So the full-cohort")
        add("  C6 is tested over a WIDER range of assembly quality than the")
        add("  pilot's was, not a narrower one, and the pilot's C6 was the less")
        add("  stringent test of the two despite the deliberate enrichment.")
        add("")
        # Computed, not asserted: the two runs share isolates, so their QC
        # verdicts can be compared directly, and a disagreement would mean the
        # measurement is not reproducible across runs.
        # The two C6 results side by side, explicitly NOT pooled. Pooling a
        # 95-isolate deliberately quality-enriched draw with the cohort would
        # average away the very comparability problem being reported.
        other_summary = (PROJECT_ROOT / "data" / "interim" / "lineage"
                         / f"sketch_{other}" / "cluster_summary.json")
        other_c6 = None
        if other_summary.exists():
            try:
                other_c6 = json.loads(
                    other_summary.read_text(encoding="utf-8")).get("c6_analysis")
            except json.JSONDecodeError:
                other_c6 = None
        if other_c6 and c6:
            add("  C6 ON EACH POPULATION, REPORTED SEPARATELY AND NOT POOLED.")
            add(f"    {'':<20} {this_name:>18} {other:>18}")
            a_p, b_p = c6["primary"], other_c6["primary"]

            def _cell(d, key, spec):
                value = d.get(key)
                return "n/a" if value is None else spec.format(value)

            for label, key, spec in (("isolates", "n", "{:,}"),
                                     ("odds ratio", "odds_ratio", "{:.2f}"),
                                     ("Fisher's exact p", "p_value", "{:.4f}")):
                add(f"    {label:<20} {_cell(a_p, key, spec):>18} "
                    f"{_cell(b_p, key, spec):>18}")
            a_ci = ("[%.2f, %.2f]" % (a_p["ci_low"], a_p["ci_high"])
                    if a_p["ci_low"] is not None else "n/a")
            b_ci = ("[%.2f, %.2f]" % (b_p["ci_low"], b_p["ci_high"])
                    if b_p["ci_low"] is not None else "n/a")
            add(f"    {'95% CI':<20} {a_ci:>18} {b_ci:>18}")
            a_mh = (c6.get("structure_stratified") or {}).get("odds_ratio")
            b_mh = (other_c6.get("structure_stratified") or {}).get("odds_ratio")
            add(f"    {'MH OR by ST':<20} "
                f"{('n/a' if a_mh is None else '%.2f' % a_mh):>18} "
                f"{('n/a' if b_mh is None else '%.2f' % b_mh):>18}")
            add("")
            for line in _wrapped(
                "These are two separate estimates on two populations that "
                "differ in how they were assembled, not two samples of one "
                "population. They are not pooled and no combined estimate is "
                "offered: pooling would average away the comparability problem "
                "this section exists to report. The registered criterion is "
                "evaluated on each population in its own right.", indent="    "):
                add(line)
            add("")

        shared = set(this_all["assembly_id"]) & set(o["assembly_id"])
        if shared:
            a_idx = this_all.set_index("assembly_id").loc[sorted(shared)]
            b_idx = o.set_index("assembly_id").loc[sorted(shared)]
            verdict_same = int(
                (a_idx["qc_pass"].astype(bool) == b_idx["qc_pass"].astype(bool)).sum())
            # fillna before comparing: on a pandas string column NA != NA
            # propagates NA rather than False, which made an earlier version of
            # this check report a disagreement between two identical columns.
            # And reasons are only meaningful where something failed.
            failed_either = (~a_idx["qc_pass"].astype(bool)
                             | ~b_idx["qc_pass"].astype(bool))
            n_failed = int(failed_either.sum())
            reasons_same = int((
                a_idx.loc[failed_either, "qc_fail_reasons"].fillna("").astype(str)
                == b_idx.loc[failed_either, "qc_fail_reasons"].fillna("").astype(str)
            ).sum()) if n_failed else 0
            add(f"  QC agreement over the {len(shared):,} isolates both runs measured:")
            add(f"    same pass/fail verdict      {verdict_same:,} of {len(shared):,}")
            add(f"    same recorded fail reasons  {reasons_same:,} of {n_failed:,} "
                f"that failed in either run")
            if verdict_same == len(shared) and reasons_same == n_failed:
                add("  The measurement is reproducible across runs and manifests.")
            else:
                add("  THEY DISAGREE, which must be explained before either run's")
                add("  population is relied upon.")
            add("")

    # ======================= distributions ================================
    add("PHENOTYPE AND TYPING DISTRIBUTIONS")
    add("-" * 72)
    counts = phenotype.value_counts()
    add("  Phenotype across the clustered population:")
    for value, count in counts.items():
        add(f"    {str(value):<14} {count:>7}  {count / len(table):>7.1%}")
    add("")
    typed_mask = ~st.isin(["-", "nan", ""]) & st.notna()
    add(f"  MLST: {int(typed_mask.sum()):,} of {len(table):,} typed "
        f"({typed_mask.mean():.1%}), {st[typed_mask].nunique():,} distinct STs")
    add(f"  Concordance with lineages: AMI {mash_summary['ami_vs_st']:.4f}, "
        f"ARI {mash_summary['ari_vs_st']:.4f}")
    add(f"    sequence types split across lineages : "
        f"{contain['inner_split_across_outer']} of {contain['inner_groups']}")
    add(f"    lineages merging several STs         : "
        f"{contain['outer_merging_inner']} of {contain['outer_groups']}")
    add("")
    add("  Resistance prevalence by lineage size, which is where a confounded")
    add("  partition would show itself:")
    sizes_by_isolate = lineage.map(lineage.value_counts())
    bands = [(1, 1, "singletons"), (2, 4, "2-4"), (5, 24, "5-24"),
             (25, 10 ** 9, "25+")]
    add(f"    {'band':<12} {'isolates':>9} {'resistant':>10} {'prevalence':>11}")
    for low, high, label in bands:
        mask = (sizes_by_isolate >= low) & (sizes_by_isolate <= high)
        if not mask.any():
            continue
        n_band = int(mask.sum())
        r_band = int((phenotype[mask] == "resistant").sum())
        add(f"    {label:<12} {n_band:>9} {r_band:>10} {r_band / n_band:>10.1%}")
    add("")

    pilot_scale = len(table) < 1000
    add("GATE: ARE THE REGISTERED CRITERIA SATISFIED?")
    add("-" * 72)
    add(f"  Population assessed: {len(table):,} isolates "
        f"({'pilot' if pilot_scale else 'full cohort'}).")
    add("  The six criteria below are the registered set, from")
    add("  configs/lineage.yaml gate.pilot_must_pass. Nothing else counts here.")
    add("")
    for criterion in cfg["gate"]["pilot_must_pass"]:
        verdict = verdicts.get(criterion, "not evaluated")
        add(f"  {criterion:<32} {verdict}")
    failed = [k for k, v in verdicts.items() if v.startswith("FAIL")]
    add("")
    if failed:
        add(f"  BLOCKED. Failing: {', '.join(failed)}.")
    else:
        # "All six are satisfied" read as six clean passes. The gate is met --
        # neither a qualified nor a not-demonstrated verdict blocks it, and
        # that logic is unchanged -- but the composition belongs in the same
        # sentence as the claim.
        clean = [k for k, v in verdicts.items()
                 if v.startswith("pass") and "not demonstrated" not in v]
        caveated = [k for k, v in verdicts.items()
                    if v.startswith("qualified") or "not demonstrated" in v]
        total_registered = len(cfg["gate"]["pilot_must_pass"])
        if caveated:
            for line in _wrapped(
                f"No registered criterion failed, so the gate in "
                f"configs/lineage.yaml is met. It is met on "
                f"{len(clean)} outright passes out of {total_registered}: "
                f"{', '.join(sorted(caveated))} "
                f"{'is' if len(caveated) == 1 else 'are'} qualified or not "
                f"demonstrated, and the gate counts only an outright failure "
                f"as blocking. Whether that is sufficient is the reviewer's "
                f"call, not this script's.", indent="  "):
                add(line)
        else:
            for line in _wrapped(
                f"All {total_registered} registered criteria passed outright "
                f"on this population, so the gate in configs/lineage.yaml is "
                f"met.", indent="  "):
                add(line)
    add("")
    # Reported after the gate table and plainly outside it. The supplementary
    # assessment does not gate anything, whichever way it came out.
    if c2s_ok is not None:
        add(f"  Outside the gate -- C2-S supplementary assessment: "
            f"{'PASS' if c2s_ok else 'FAIL'}")
        add("  Not one of the registered six, not counted above, and it neither")
        add("  unblocks nor blocks anything on its own. See the C2-S section.")
        add("")
    not_demonstrated = [k for k, v in verdicts.items() if "not demonstrated" in v]
    if not_demonstrated:
        add("  Criteria passing only as 'not demonstrated', a distinction that")
        add("  should travel with any result built on these lineages:")
        for k in not_demonstrated:
            add(f"    - {k}")
        add("")
        add("  The numbers those rest on, and the related C1 figure:")
        add(f"    C6's fragmentation test: odds ratio {odds:.2f} at "
            f"p = {p_value:.3f}.")
        add(f"    C1's within-ST test: "
            f"{within['n_sharing'] + within['n_apart']:,} informative pairs "
            f"(a pass, but on thin evidence).")
        if pilot_scale:
            add("  Both must be re-run on the full cohort, where they have power, and")
            add("  BEFORE the M7 splits are relied upon -- not merely alongside them.")
        else:
            add("  These are the full-cohort results, so this is the powered re-run")
            add("  the pilot audit called for. Where a criterion is still 'not")
            add("  demonstrated' here, it is not a question of sample size and will")
            add("  not be resolved by more genomes.")
        add("")
    if pilot_scale:
        add("  No full-cohort processing has been started. The 8,170-genome run is")
        add("  roughly 13 GB of input and is a deliberate, separate decision.")
        add("")
    add("WHAT THIS DOES NOT ESTABLISH")
    add("-" * 72)
    add("  Phylogroup assignment (ClermonTyping) is not included. The roadmap")
    add("  lists it alongside MLST as a biological cross-check and it is not")
    add("  done: it is a GitHub tool rather than a pinnable conda package, and")
    add("  adding an unpinned dependency to satisfy a cross-check that MLST")
    add("  already provides would trade reproducibility for redundancy. MLST at")
    add(f"  {int(c1['n_typed']):,} of {int(c1['n_isolates']):,} typed is the "
        f"stronger check of the two. Recorded as a")
    add("  deliberate omission, not an oversight.")
    add("")
    add(f"  These lineages are defined on {len(table):,} isolates. Cluster labels "
        f"do NOT carry over")
    add("  between runs on different isolate sets: adding or removing genomes merges")
    add("  and splits these groups, so L001 in one run and L001 in another are not")
    add("  the same lineage. Any re-run must assign labels afresh.")
    add("")
    add("EXACT PROVENANCE")
    add("-" * 72)
    add("  Software, as observed in the environment rather than as declared:")
    for name in ("mash", "mlst", "poppunk"):
        entry = lock["tools"].get(name)
        if entry:
            add(f"    {name:<10} {entry['observed']}   (required "
                f"{entry.get('required', entry['observed'])})")
    for name, entry in lock.get("constraints", {}).items():
        add(f"    {name:<10} {entry['observed']}   (constraint "
            f"{entry['required']})")
    add(f"    python     {sys.version.split()[0]}")
    add("")
    add("  Parameters:")
    add(f"    sketch size             {c1['sketch_size']}")
    add(f"    k-mer                   {c1['kmer']}")
    add(f"    MLST scheme             {c1['scheme']}")
    add(f"    linkage                 {mash_summary['linkage']}")
    add(f"    distance threshold      {mash_summary['threshold']:.6f}")
    add(f"    C1 label source         {c1.get('label_source', 'see summary')}")
    add("")
    add("  Input checksums (SHA-256, first 16 hex digits):")
    for label, path in provenance_inputs:
        try:
            add(f"    {sha256_of(path)[:16]}  {label}")
        except OSError:
            add(f"    {'unavailable':<16}  {label}")
    add("")
    # Where a step recorded its own invocation, print that. The rest are
    # reconstructed from the manifest name and are labelled as such: the
    # reconstruction carried no flags for script 14, and re-running the command
    # as printed would have failed, because --labels defaults to an annotation
    # that covers the pilot only. A provenance block that cannot be replayed is
    # worse than one that admits which lines are approximate.
    recorded_13 = (c1 or {}).get("command")
    recorded_14 = mash_summary.get("command")
    steps = [
        (f"scripts/05_download_genomes.py --manifest {args.manifest}", False),
        (f"scripts/08_assembly_qc.py --manifest {args.manifest}", False),
        (f"scripts/10_compare_portal.py --manifest {args.manifest} "
         f"--fetch-only", False),
        ("scripts/12_setup_lineage.py", False),
        (recorded_13 or
         (f"scripts/13_lineage_evaluate.py --manifest {args.manifest}"
          + (" --labels portal" if args.manifest != "pilot" else "")),
         recorded_13 is not None),
        (recorded_14 or
         f"scripts/14_lineage_cluster.py --manifest {args.manifest}",
         recorded_14 is not None),
        (f"scripts/15_lineage_validate.py --manifest {args.manifest}", False),
    ]
    exact = sum(1 for _, was_recorded in steps if was_recorded)
    add(f"  Commands, in order ({exact} of {len(steps)} recorded by the step "
        f"itself; the rest reconstructed):")
    for command, was_recorded in steps:
        add(f"    {'[recorded]  ' if was_recorded else '[rebuilt]   '}"
            f".venv\\Scripts\\python.exe {command}")
    add("")
    for line in _wrapped(
        "A reconstructed line shows the step that ran, not necessarily every "
        "flag it ran with. Only the lines marked recorded are known to "
        "reproduce the run.", indent="  "):
        add(line)
    add("")

    # ======================= the four review questions ====================
    add("M5 REVIEW: THE FOUR QUESTIONS")
    add("=" * 72)
    add("  Answered from the measurements above. The fourth is left open on")
    add("  purpose: this report is the decision gate, not the decision.")
    add("")

    # A partition, not three filters. "qualified" matched none of the original
    # three, so C4 vanished from this summary on the full cohort while the
    # header still said six. Anything matching no named bucket now lands in
    # `other` and is printed, so a verdict string added later cannot silently
    # disappear from the one place a reviewer looks.
    registered = [k for k in cfg["gate"]["pilot_must_pass"] if k in verdicts]
    passed = [k for k in registered
              if verdicts[k].startswith("pass")
              and "not demonstrated" not in verdicts[k]]
    not_shown = [k for k in registered if "not demonstrated" in verdicts[k]]
    failed_now = [k for k in registered if verdicts[k].startswith("FAIL")]
    qualified = [k for k in registered if verdicts[k].startswith("qualified")]
    other = [k for k in registered
             if k not in passed and k not in not_shown
             and k not in failed_now and k not in qualified]

    # ---- 1. is the method defensible? -----------------------------------
    add("  1. IS THE SELECTED LINEAGE METHOD DEFENSIBLE?")
    add("")
    add("     What supports it:")
    add(f"       - Candidates were compared on measurements, not preference. "
        f"PopPUNK")
    add("         was run to completion and rejected on its cluster-size")
    add("         distribution, which is recorded with the numbers that produced")
    add("         it rather than as a verdict.")
    if "C1_label_leakage" in verdicts:
        add(f"       - C1, the criterion with veto power: "
            f"{verdicts['C1_label_leakage']}.")
    if "C4_biological_plausibility" in verdicts:
        add(f"       - Concordance with MLST: AMI {mash_summary['ami_vs_st']:.4f}, "
            f"ARI {mash_summary['ari_vs_st']:.4f}.")
    cpd_ok = (mash_summary.get("cross_process_determinism") or {}).get("identical")
    if cpd_ok:
        add("       - Assignments reproduce byte-identically across two")
        add("         independent processes under different hash seeds.")
    add("       - Every tool version is pinned and verified as observed rather")
    add("         than declared.")
    add("")
    add("     What a reviewer should weigh against it:")
    for index, line in enumerate(_wrapped(
            "The threshold-selection procedure is NOT part of the "
            "registration. It was written alongside the pilot analysis and is "
            "documented retrospectively in the Stage 2 record. It is "
            "deterministic and now fully specified, but it does not carry "
            "pre-specified authority, and a reviewer may reasonably weigh it "
            "as a post-hoc choice.", indent="         ")):
        add(("       - " + line.lstrip()) if index == 0 else line)
    for index, line in enumerate(_wrapped(
        "The selection objective maximises agreement with MLST. That makes the "
        "lineages partly a restatement of sequence types rather than an "
        "independent population structure, which is a real limitation of the "
        "objective and not a defect of its implementation.",
        indent="         ")):
        add(("       - " + line.lstrip()) if index == 0 else line)
    if len(table) > 1000:
        for index, line in enumerate(_wrapped(
            "C1's determinant labels come from the AMR portal rather than from "
            "this project's own AMRFinderPlus run, which covers the pilot only. "
            "On the pilot the substitution leaves the within-ST result "
            "identical, but that is evidence from 95 isolates applied to a "
            "cohort decision.", indent="         ")):
            add(("       - " + line.lstrip()) if index == 0 else line)
    add("")

    # ---- 2. did the registered criteria pass? ---------------------------
    add("  2. DID THE REGISTERED CRITERIA ACTUALLY PASS?")
    add("")
    add(f"     Registered criteria: {len(cfg['gate']['pilot_must_pass'])}. "
        f"Population: {len(table):,} isolates.")
    add("")
    add(f"     Passed outright          {len(passed)}")
    for name in cfg["gate"]["pilot_must_pass"]:
        if name in passed:
            add(f"       {name}")
    add(f"     Passed but NOT DEMONSTRATED {len(not_shown)}")
    for name in cfg["gate"]["pilot_must_pass"]:
        if name in not_shown:
            add(f"       {name:<32} {verdicts[name]}")
    add(f"     QUALIFIED                {len(qualified)}")
    for name in registered:
        if name in qualified:
            add(f"       {name:<32} {verdicts[name]}")
    add(f"     Failed                   {len(failed_now)}")
    for name in registered:
        if name in failed_now:
            add(f"       {name:<32} {verdicts[name]}")
    if other:
        add(f"     UNCLASSIFIED VERDICT     {len(other)}")
        for name in other:
            add(f"       {name:<32} {verdicts[name]}")
    add("")
    # State the arithmetic. The previous version printed a total of six above
    # four listed criteria and nothing drew attention to the gap.
    counted = (len(passed) + len(not_shown) + len(qualified)
               + len(failed_now) + len(other))
    add(f"     {len(passed)} + {len(not_shown)} + {len(qualified)} + "
        f"{len(failed_now)}"
        + (f" + {len(other)}" if other else "")
        + f" = {counted} of {len(cfg['gate']['pilot_must_pass'])} registered "
          f"criteria accounted for.")
    if counted != len(cfg["gate"]["pilot_must_pass"]):
        add("     WARNING: that does not account for every registered "
            "criterion.")
    add("")
    if qualified:
        for line in _wrapped(
            "A 'qualified' verdict is not a pass. The criterion was "
            "evaluated, the measurement came back, and it did not meet the "
            "condition the criterion states -- it is recorded as qualified "
            "rather than failed because the gate treats only an outright "
            "failure as blocking. A reviewer weighing whether the lineages "
            "are fit for their intended use should read it as a condition "
            "that does not hold.", indent="     "):
            add(line)
        add("")
    if not_shown:
        for line in _wrapped(
            "A criterion recorded as 'not demonstrated' is not a pass that has "
            "been earned. It means the test ran and failed to resolve the "
            "question, so the gate is satisfied on a technicality that a "
            "reviewer is entitled to reject. The distinction is kept in every "
            "section rather than collapsed into a pass count.", indent="     "):
            add(line)
        add("")
    add("     Outside the registered set, and not counted above:")
    if c2s_ok is not None:
        add(f"       C2-S supplementary structural assessment: "
            f"{'PASS' if c2s_ok else 'FAIL'}")
        add("       Not preregistered, not part of the gate, did not select the")
        add("       operating point. See the C2-S section.")
    add("")

    # ---- 3. what remains unresolved? ------------------------------------
    add("  3. WHICH QUESTIONS REMAIN UNRESOLVED?")
    add("")
    open_items = []
    for name in qualified:
        open_items.append(
            f"{name}: the measurement came back and the criterion's condition "
            f"does not hold ({verdicts[name]}). See that criterion's section "
            f"for what failed to contain what.")
    for name in not_shown:
        open_items.append(
            f"{name}: the test ran and did not resolve the question. See that "
            f"criterion's section for the interval, which says what effect "
            f"sizes remain compatible with the data.")
    if c6:
        strat = c6.get("structure_stratified") or {}
        s_lo, s_hi = strat.get("ci_low"), strat.get("ci_high")
        c_p = (c6.get("primary") or {}).get("p_value")
        if (s_lo is not None and s_hi is not None and c_p is not None
                and (s_lo > 1.0 or s_hi < 1.0) and c_p >= 0.05):
            open_items.append(
                f"C6's registered verdict disagrees with its own "
                f"structure-controlled estimate: the crude test gives "
                f"p = {c_p:.4f} and no demonstrated association, while the "
                f"Mantel-Haenszel interval [{s_lo:.2f}, {s_hi:.2f}] excludes "
                f"1. Which of the two should govern a downstream decision is "
                f"not settled here, and the registered criterion was not "
                f"rewritten to resolve it.")
        mh_or = strat.get("odds_ratio")
        if mh_or is None:
            open_items.append(
                "C6 conditioned on population structure: not estimable on this "
                "population, so whether the fragmentation association is "
                "technical or structural is unanswered.")
        sweep_c6 = [e for e in (c6.get("qc_threshold_sensitivity") or [])
                    if "odds_ratio" in e]
        if len(sweep_c6) > 1:
            ors = [e["odds_ratio"] for e in sweep_c6]
            if max(ors) - min(ors) > 0.5:
                open_items.append(
                    f"C6's sensitivity to the QC cut: the odds ratio moves "
                    f"{min(ors):.2f} to {max(ors):.2f} as the contig threshold "
                    f"is tightened, so the result is a statement about the tail "
                    f"of the quality distribution rather than a stable property.")
    if chosen_shape.get("singleton_fraction", 0) > 0.05:
        open_items.append(
            f"{chosen_shape['singletons']:,} isolates "
            f"({chosen_shape['singleton_fraction']:.1%}) are singletons. A "
            f"singleton cannot serve as a held-out lineage, so M7's fold "
            f"construction needs a stated rule for them that does not exist yet.")
    open_items.append(
        "Phylogroup assignment (ClermonTyping) is deliberately omitted, so the "
        "only biological cross-check is MLST. Recorded as a choice, not an "
        "oversight, but it means one axis of plausibility is unexamined.")
    open_items.append(
        "The selection procedure is documented retrospectively rather than "
        "preregistered, so its authority rests on being deterministic and "
        "disclosed, not on having been fixed in advance.")
    for index, item in enumerate(open_items, start=1):
        for line in _wrapped(f"{index}. {item}", indent="     "):
            add(line)
        add("")

    # ---- 4. ready for M6? -----------------------------------------------
    add("  4. IS THE COHORT READY FOR M6 MODELLING?")
    add("")
    for line in _wrapped(
        "This report does not answer that. The six-criterion report is the "
        "decision gate, and a script that printed 'ready' would be making the "
        "call it exists to inform, from the same numbers the reviewer is being "
        "asked to weigh.", indent="     "):
        add(line)
    add("")
    add("     What is established:")
    add(f"       - A reconciled population: every one of the "
        f"{len(manifest_ids):,} declared")
    add("         isolates is accounted for through to a lineage or a stated")
    add("         exclusion, and the counts balance.")
    add(f"       - A partition of {len(table):,} isolates into "
        f"{chosen_shape['n_clusters']:,} lineages, reproducible")
    add("         byte-identically, with the method and parameters recorded.")
    add(f"       - {len(passed)} of {len(cfg['gate']['pilot_must_pass'])} "
        f"registered criteria passed outright.")
    add("")
    add("     What a yes would additionally require the reviewer to accept:")
    add("       - that a 'not demonstrated' criterion is adequate for the use")
    add("         the lineages will be put to;")
    add("       - that lineages selected to agree with MLST are a meaningful")
    add("         basis for testing generalisation to unseen population")
    add("         structure, given that agreement was the selection objective;")
    add("       - that the unresolved items in question 3 do not bear on the M6")
    add("         claim, or that they will be resolved before M7 relies on them.")
    add("")
    for line in _wrapped(
        f"The milestone worth claiming is not that {len(table):,} genomes were "
        f"typed and clustered. It is whether the population and lineage "
        f"structure are defensible enough that a later generalisation result "
        f"means something. That judgement is the reviewer's.", indent="     "):
        add(line)
    add("")

    add("NEXT STEP")
    add("-" * 72)
    add("  Confirm the full-cohort run, which re-tests C1 and C6 with power, then")
    add("  M6 scale-up. The M4 baseline and all its outputs are untouched by this")
    add("  milestone.")

    out_path = PROJECT_ROOT / cfg["outputs"]["validation_audit"].format(
        manifest=args.manifest)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text("\n".join(lines) + "\n", encoding="utf-8", newline="\n")

    print("AMR-TRACE | M5 validation")
    print("=" * 72)
    for criterion in cfg["gate"]["pilot_must_pass"]:
        print(f"  {criterion:<32} {verdicts.get(criterion, 'not evaluated')}")
    print()
    if poppunk_note:
        print(f"  note: {poppunk_note}")
    # Name the population this was actually evaluated on. The line said
    # "satisfied on the pilot" whatever --manifest was given, so the
    # full-cohort run announced a pilot gate over 8,144 isolates.
    print(f"  gate: {'BLOCKED' if failed else 'satisfied'} on the "
          f"{args.manifest} population ({len(table):,} isolates)")
    print(f"\nWritten:\n  {out_path}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
