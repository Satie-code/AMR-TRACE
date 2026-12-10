"""
AMR-TRACE | Our annotations versus the AMR Portal's (milestone M3, part 5)

Compares the AMR determinants we called ourselves against the ones the AMR
Portal published for the same assemblies, and characterises every
disagreement.

WHAT THIS COMPARISON CAN AND CANNOT ESTABLISH
---------------------------------------------
It is NOT a version-controlled reproduction. Two things found while building
it make that impossible, and both belong in the write-up:

1. The portal's genotype table records `annotation_tool_version` as the
   METTANNOTATOR version (1.5.0 "Fast" or 1.6.0 "Full"), not an
   AMRFinderPlus version. The AMRFinderPlus and database versions behind each
   row are not recorded, so we cannot verify per assembly that the portal used
   the 4.0.23 / 2025-07-16.1 pair we pinned.

2. The portal's `amrfinderplus_method` values are BLASTP, i.e. AMRFinderPlus
   was run in PROTEIN mode over proteins predicted by mettannotator's gene
   caller. We ran it in translated-NUCLEOTIDE mode directly on the assembly.
   These are different detection procedures, not different settings of one
   procedure.

Protein mode can only find a determinant the gene caller already predicted as
a gene; a determinant interrupted by a contig boundary, or called as a
pseudogene, is invisible to it. Nucleotide mode searches the assembly itself.
The testable prediction is therefore that our run finds MORE determinants,
and that the excess is larger in fragmented assemblies.

So this script measures the combined effect of pipeline mode, possible version
differences, and parameters. It separates what it can -- by stratifying on
mettannotator mode and on assembly fragmentation -- and states plainly what it
cannot attribute.

Usage (PowerShell, from the project root):
    .venv\\Scripts\\python.exe scripts\\10_compare_portal.py --manifest pilot
"""

from __future__ import annotations

import argparse
import hashlib
import json
import re
import sys
from pathlib import Path

import duckdb
import pandas as pd
import yaml
from scipy import stats

# Columns script 11 selects on by name, plus the identifiers and the mode
# fields the audit reports. Asserted after the remote query.
EXPECTED_PORTAL_COLUMNS = {
    "assembly_id",
    "element_symbol",
    "element_type",
    "element_subtype",
    "drug_subclass",
}

# Gene symbols, methods, subclasses and accessions as the catalogue writes
# them: alphanumerics, underscore, dot, parentheses, hyphen, slash, apostrophe
# (aac(6')-Ib), comma, plus and space.
#
# The first character is restricted more tightly than the rest, which is the
# whole point of splitting the two classes. Hyphen and plus are legitimate
# INSIDE a value -- blaTEM-1, BETA-LACTAM -- but a value that STARTS with
# = + - @ or a control character is the spreadsheet-formula vector, and no
# real determinant name begins that way. Allowing them only in interior
# positions keeps blaTEM-1 intact while still refusing "=cmd()".
#
# A closed set, and a refusal rather than a rewrite: see the call site for why
# escaping would trade a spreadsheet bug for a data-integrity one.
SAFE_PORTAL_VALUE = re.compile(r"(?:[A-Za-z0-9_.(][A-Za-z0-9_.()\-/',+ ]*)?")

PROJECT_ROOT = Path(__file__).resolve().parents[1]
CONFIG_PATH = PROJECT_ROOT / "configs" / "amrfinder.yaml"
COHORT_CONFIG = PROJECT_ROOT / "configs" / "cohort.yaml"

MANIFESTS = {
    "pilot": PROJECT_ROOT / "data" / "metadata" / "pilot_manifest.tsv",
    "full": PROJECT_ROOT / "data" / "metadata" / "assembly_manifest.tsv",
}


def bounded_int(value, name: str, low: int, high: int) -> int:
    """Validate a config value before it reaches a DuckDB SET statement.

    Duplicated from scripts/01_build_cohort.py deliberately: these two
    scripts must not be able to drift apart through a shared helper being
    changed for one of them. A SET statement cannot be parameterised, so the
    value is checked rather than bound.
    """
    try:
        number = int(value)
    except (TypeError, ValueError) as exc:
        raise ValueError(
            f"configs/cohort.yaml: {name} must be an integer, got {value!r}"
        ) from exc
    if not low <= number <= high:
        raise ValueError(
            f"configs/cohort.yaml: {name} must be between {low} and {high}, got {number}"
        )
    return number


def fetch_portal(accessions: list[str], cohort_cfg: dict) -> pd.DataFrame:
    """Read the portal's genotype rows for these assemblies."""
    source = cohort_cfg["source"]
    repro = cohort_cfg["reproducibility"]
    url = f"{source['base_url']}/{source['release']}/genotype.parquet"

    con = duckdb.connect()
    con.execute("SET enable_progress_bar = false")
    con.execute(f"SET http_retries = {bounded_int(repro['http_retries'], 'http_retries', 0, 100)}")
    con.execute(
        f"SET http_retry_wait_ms = "
        f"{bounded_int(repro['http_retry_wait_ms'], 'http_retry_wait_ms', 0, 60000)}"
    )
    con.execute(f"SET http_timeout = {bounded_int(repro['http_timeout_s'], 'http_timeout_s', 1, 3600)}")

    return con.execute(
        """
        SELECT assembly_ID            AS assembly_id,
               amr_element_symbol     AS element_symbol,
               element_type,
               element_subtype,
               class                  AS drug_class,
               subclass               AS drug_subclass,
               amrfinderplus_method   AS method,
               annotation_tool_version,
               annotation_tool_mode,
               reference_sequence_coverage AS coverage,
               reference_sequence_identity AS identity
        FROM read_parquet($url)
        WHERE assembly_ID IN (SELECT unnest($accessions))
        """,
        {"url": url, "accessions": accessions},
    ).df()


def gene_sets(frame: pd.DataFrame, subtype: str) -> dict[str, set[str]]:
    subset = frame[
        (frame["element_type"] == "AMR") & (frame["element_subtype"] == subtype)
    ]
    return {
        accession: set(group["element_symbol"].dropna())
        for accession, group in subset.groupby("assembly_id")
    }


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--manifest", choices=sorted(MANIFESTS), default="pilot")
    parser.add_argument("--fetch-only", action="store_true",
                        help="write the portal cache and its provenance "
                             "sidecar, without comparing against our own "
                             "annotations (which may not cover the manifest)")
    args = parser.parse_args()

    with CONFIG_PATH.open(encoding="utf-8") as handle:
        cfg = yaml.safe_load(handle)
    with COHORT_CONFIG.open(encoding="utf-8") as handle:
        cohort_cfg = yaml.safe_load(handle)

    long_path = PROJECT_ROOT / cfg["outputs"]["features_long"].format(
        manifest=args.manifest)
    qc_path = PROJECT_ROOT / cfg["outputs"]["qc_table"].format(
        manifest=args.manifest)
    if not args.fetch_only and (not long_path.exists() or not qc_path.exists()):
        print("ERROR: run scripts 07, 08 and 09 first.", file=sys.stderr)
        return 2

    manifest = pd.read_csv(MANIFESTS[args.manifest], sep="\t", dtype=str)
    accessions = manifest["assembly_id"].tolist()
    ours = pd.read_csv(long_path, dtype={"element_symbol": str})
    qc = pd.read_csv(qc_path).set_index("assembly_id")

    print("AMR-TRACE | Our annotations vs the AMR Portal")
    print("=" * 72)
    print(f"Assemblies   : {len(accessions)}")
    print("Querying the portal genotype table ...")
    portal = fetch_portal(accessions, cohort_cfg)
    print(f"Portal rows  : {len(portal)} for {portal['assembly_id'].nunique()} assemblies")

    # Saved so that downstream scripts -- script 11's portal-features variant
    # in particular -- can use the portal's calls without re-querying the
    # network, keeping the one network boundary in one script.
    #
    # An earlier version of this comment claimed that writing the cache here
    # meant "a later run cannot silently pick up a different portal release".
    # That was not true: nothing recorded which release the cache came from,
    # so a stale file would have been read without complaint and any
    # difference blamed on annotation quality. The sidecar below is what
    # actually makes the claim hold, and script 11 verifies it.
    portal_path = PROJECT_ROOT / cfg["outputs"]["portal_genotype"].format(
        manifest=args.manifest
    )
    provenance_path = PROJECT_ROOT / cfg["outputs"]["portal_provenance"].format(
        manifest=args.manifest
    )

    # These rows crossed a network boundary, and script 11 selects on four of
    # these columns by name. An unexpected shape has to stop the pipeline
    # here, where it is one clear error, rather than become a silently empty
    # filter there.
    missing = EXPECTED_PORTAL_COLUMNS - set(portal.columns)
    if missing:
        print(
            f"ERROR: the portal returned no {sorted(missing)} column(s).\n"
            "The genotype table's schema has changed; check the release notes "
            "before trusting any comparison built on it.",
            file=sys.stderr,
        )
        return 2

    # Values are validated rather than escaped. Escaping a leading '=' or '-'
    # for spreadsheet safety would rewrite the value, and a gene symbol that
    # arrives at script 11 as "'=tet(A)" is a different gene from "tet(A)" --
    # a data-integrity bug traded for a spreadsheet one. Refusing loudly keeps
    # the data exactly as the portal published it.
    offending = {}
    for column in sorted(EXPECTED_PORTAL_COLUMNS):
        values = portal[column].dropna().astype(str)
        rejected = sorted(set(values[~values.str.fullmatch(SAFE_PORTAL_VALUE)]))
        if rejected:
            offending[column] = rejected[:5]
    if offending:
        print(
            "ERROR: the portal returned values outside the expected character "
            f"set:\n  {offending}\n"
            "These are written to CSV and read back by script 11. Inspect them "
            "before widening SAFE_PORTAL_VALUE.",
            file=sys.stderr,
        )
        return 2

    portal_path.parent.mkdir(parents=True, exist_ok=True)
    portal.sort_values(["assembly_id", "element_symbol"]).to_csv(
        portal_path, index=False, lineterminator="\n"
    )
    provenance_path.write_text(
        json.dumps(
            {
                "release": cohort_cfg["source"]["release"],
                "base_url": cohort_cfg["source"]["base_url"],
                "table": cohort_cfg["source"]["table"],
                "manifest": args.manifest,
                "n_rows": int(len(portal)),
                "n_assemblies": int(portal["assembly_id"].nunique()),
                "columns": sorted(portal.columns),
                "sha256": hashlib.sha256(portal_path.read_bytes()).hexdigest(),
                "written_by": Path(__file__).name,
            },
            indent=2,
            sort_keys=True,
        )
        + "\n",
        encoding="utf-8",
        newline="\n",  # .gitattributes declares LF for .json; honour it here too
    )

    if args.fetch_only:
        covered = portal["assembly_id"].nunique()
        print("\nFetch only: no comparison run.")
        print(f"  portal covers {covered:,} of {len(accessions):,} assemblies "
              f"({len(accessions) - covered:,} absent)")
        print(f"\nWritten:\n  {portal_path}\n  {provenance_path}")
        return 0

    absent = sorted(set(accessions) - set(portal["assembly_id"]))

    # Per-assembly mettannotator provenance (constant within an assembly).
    provenance = (
        portal.groupby("assembly_id")
        .agg(
            tool_version=("annotation_tool_version", "first"),
            tool_mode=("annotation_tool_mode", "first"),
            methods=("method", lambda s: "|".join(sorted(set(s.dropna())))),
        )
    )

    rows: list[dict] = []
    for subtype, label in (("AMR", "acquired"), ("POINT", "point")):
        portal_sets = gene_sets(portal, subtype)
        our_sets = gene_sets(ours, subtype)
        for accession in accessions:
            theirs = portal_sets.get(accession, set())
            mine = our_sets.get(accession, set())
            union = theirs | mine
            rows.append({
                "assembly_id": accession,
                "subtype": subtype,
                "subtype_label": label,
                "in_portal_table": accession in set(portal["assembly_id"]),
                "n_portal": len(theirs),
                "n_ours": len(mine),
                "n_shared": len(theirs & mine),
                "n_portal_only": len(theirs - mine),
                "n_ours_only": len(mine - theirs),
                "jaccard": (len(theirs & mine) / len(union)) if union else float("nan"),
                "portal_only": ";".join(sorted(theirs - mine)),
                "ours_only": ";".join(sorted(mine - theirs)),
                "tool_version": provenance["tool_version"].get(accession, ""),
                "tool_mode": provenance["tool_mode"].get(accession, ""),
                "qc_pass": bool(qc.at[accession, "qc_pass"]),
                "n_contigs": int(qc.at[accession, "n_contigs_measured"]),
            })

    comparison = pd.DataFrame(rows)
    out_csv = PROJECT_ROOT / cfg["outputs"]["portal_comparison"]
    out_csv.parent.mkdir(parents=True, exist_ok=True)
    comparison.to_csv(out_csv, index=False, lineterminator="\n")

    # ---- per-gene agreement, acquired genes only -------------------------
    acquired = comparison[comparison["subtype"] == "AMR"]
    compared = acquired[acquired["in_portal_table"]]

    portal_sets = gene_sets(portal, "AMR")
    our_sets = gene_sets(ours, "AMR")
    symbols = sorted(
        {s for a in compared["assembly_id"] for s in portal_sets.get(a, set())}
        | {s for a in compared["assembly_id"] for s in our_sets.get(a, set())}
    )
    per_gene_rows = []
    for symbol in symbols:
        in_portal = {a for a in compared["assembly_id"] if symbol in portal_sets.get(a, set())}
        in_ours = {a for a in compared["assembly_id"] if symbol in our_sets.get(a, set())}
        per_gene_rows.append({
            "element_symbol": symbol,
            "n_portal": len(in_portal),
            "n_ours": len(in_ours),
            "n_both": len(in_portal & in_ours),
            "n_portal_only": len(in_portal - in_ours),
            "n_ours_only": len(in_ours - in_portal),
        })
    per_gene = pd.DataFrame(per_gene_rows).sort_values(
        ["n_portal_only", "n_ours_only"], ascending=False
    )
    per_gene_path = out_csv.with_name(out_csv.stem.replace("portal_vs_ours", "portal_vs_ours_by_gene") + ".csv")
    per_gene.to_csv(per_gene_path, index=False, lineterminator="\n")

    # A symbol we never call but the portal always calls, or vice versa, is a
    # systematic difference (namespace, version, or mode) rather than a
    # per-genome detection difference. Separating these two is the whole point.
    systematic_portal = per_gene[(per_gene["n_both"] == 0) & (per_gene["n_portal"] > 0)]
    systematic_ours = per_gene[(per_gene["n_both"] == 0) & (per_gene["n_ours"] > 0)]

    # ---- audit ------------------------------------------------------------
    lines = [
        "AMR-TRACE | PORTAL COMPARISON AUDIT",
        "=" * 72,
        f"Manifest                  : {args.manifest} ({len(accessions)} assemblies)",
        f"Present in portal genotype: {int(acquired['in_portal_table'].sum())}",
        f"Absent from portal        : {len(absent)}",
        "",
        "WHAT THIS COMPARISON MEASURES",
        "-" * 72,
        "The portal ran AMRFinderPlus in PROTEIN mode (method = BLASTP) over",
        "proteins predicted by mettannotator's gene caller. We ran it in",
        "translated-NUCLEOTIDE mode on the assembly itself. The portal does not",
        "record an AMRFinderPlus or database version per row -- its",
        "annotation_tool_version is the mettannotator version -- so version",
        "differences cannot be ruled out either.",
        "",
        "Disagreements below are therefore the combined effect of detection",
        "mode, possible version differences and parameters. They are NOT",
        "evidence that either pipeline is wrong.",
        "",
        "PORTAL PIPELINE VERSIONS IN THIS SET",
        "-" * 72,
    ]
    for (version, mode), group in portal.groupby(
        ["annotation_tool_version", "annotation_tool_mode"]
    ):
        lines.append(
            f"  mettannotator {version} / {mode:<6}: "
            f"{group['assembly_id'].nunique():>4} assemblies, {len(group):>5} rows"
        )
    lines += [
        "",
        "  Two pipeline versions inside one release is itself a confounder: the",
        "  portal's own feature values are not produced by a single procedure.",
        "  Any analysis that uses portal annotations as features must stratify",
        "  on this. Ours do not have that problem -- one tool, one database, one",
        "  mode, recorded in configs/amrfinder_versions.lock.json.",
        "",
        "METHODS RECORDED BY THE PORTAL",
        "-" * 72,
    ]
    for method, count in portal["method"].value_counts().items():
        lines.append(f"  {str(method):<24}: {count:>6} rows")
    lines += ["", "METHODS IN OUR RUN", "-" * 72]
    for method, count in ours["method"].value_counts().items():
        lines.append(f"  {str(method):<24}: {count:>6} rows")
    lines.append("")

    for subtype, label in (("AMR", "ACQUIRED GENES"), ("POINT", "POINT MUTATIONS")):
        subset = comparison[
            (comparison["subtype"] == subtype) & comparison["in_portal_table"]
        ]
        lines += [f"{label}: PER-ASSEMBLY AGREEMENT", "-" * 72]
        if subset.empty:
            lines += ["  no assemblies to compare", ""]
            continue
        identical = int((subset["n_portal_only"] + subset["n_ours_only"] == 0).sum())
        lines += [
            f"  assemblies compared       : {len(subset)}",
            f"  identical gene sets       : {identical} ({100 * identical / len(subset):.1f}%)",
            f"  median Jaccard            : {subset['jaccard'].median():.4f}",
            f"  total portal-only calls   : {int(subset['n_portal_only'].sum())}",
            f"  total ours-only calls     : {int(subset['n_ours_only'].sum())}",
            f"  mean per assembly: portal {subset['n_portal'].mean():.2f}, "
            f"ours {subset['n_ours'].mean():.2f}",
            "",
        ]
        lines.append("  By mettannotator mode:")
        for mode, group in subset.groupby("tool_mode"):
            lines.append(
                f"    {str(mode):<6}: n={len(group):<4} median Jaccard "
                f"{group['jaccard'].median():.4f}  "
                f"portal-only {int(group['n_portal_only'].sum()):>4}  "
                f"ours-only {int(group['n_ours_only'].sum()):>4}"
            )
        lines.append("")
        lines.append("  By assembly QC status:")
        for passed, group in subset.groupby("qc_pass"):
            state = "passed" if passed else "failed"
            lines.append(
                f"    {state:<6}: n={len(group):<4} median Jaccard "
                f"{group['jaccard'].median():.4f}  "
                f"ours-only per assembly {group['n_ours_only'].mean():.2f}  "
                f"portal-only per assembly {group['n_portal_only'].mean():.2f}"
            )
        if subset["n_contigs"].nunique() > 2:
            correlation = subset["n_contigs"].corr(subset["n_ours_only"], method="spearman")
            lines += [
                "",
                f"  Spearman rho(contig count, calls only we made) = {correlation:+.4f}",
            ]
            # State what the number shows, not what was predicted. The
            # prediction going in was that nucleotide mode would gain most in
            # fragmented assemblies; a rho near zero refutes that, and saying
            # otherwise would be fitting the interpretation to the hypothesis.
            if abs(correlation) < 0.15:
                lines += [
                    "  This is effectively no association. The prediction that",
                    "  nucleotide mode would recover most of its extra calls in",
                    "  fragmented assemblies is NOT supported: the excess is",
                    "  distributed across assemblies regardless of contiguity.",
                    "  The stratification by annotation mode above is where the",
                    "  difference actually lives.",
                ]
            elif correlation > 0:
                lines += [
                    "  Positive: the extra calls concentrate in fragmented",
                    "  assemblies, consistent with nucleotide mode recovering",
                    "  determinants a gene caller missed at contig boundaries.",
                ]
            else:
                lines += [
                    "  Negative: the extra calls concentrate in CONTIGUOUS",
                    "  assemblies, which the contig-boundary explanation does not",
                    "  account for. Investigate before relying on either set.",
                ]
        lines.append("")

    # ---- is the portal's own pipeline mode a batch effect? ---------------
    # This is the question that decides whether portal annotations could be
    # used as features at all. Mode changes what gets detected (shown above),
    # so if mode also correlates with phenotype or with source database, then
    # portal-derived features carry a batch effect aligned with the label --
    # and a model trained on them would partly be learning which pipeline
    # processed the genome.
    lines += ["IS THE PORTAL'S ANNOTATION MODE A BATCH EFFECT?", "-" * 72]
    cohort_meta = pd.read_csv(
        PROJECT_ROOT / "data" / "metadata" / "cohort.csv", dtype=str
    )[["assembly_id", "source_database", "collection_year"]]
    mode_table = (
        acquired[acquired["in_portal_table"]]
        .merge(manifest[["assembly_id", "phenotype"]], on="assembly_id", how="left")
        .merge(cohort_meta, on="assembly_id", how="left")
    )
    crosstab = pd.crosstab(mode_table["tool_mode"], mode_table["phenotype"])
    lines.append("  Annotation mode against phenotype:")
    for mode, row in crosstab.iterrows():
        total = int(row.sum())
        resistant = int(row.get("resistant", 0))
        lines.append(
            f"    {str(mode):<6}: n={total:<4} resistant {resistant:>4} "
            f"({100 * resistant / total:.1f}%)"
        )
    if crosstab.shape == (2, 2):
        odds, p_value = stats.fisher_exact(crosstab.to_numpy())
        lines.append(f"    Fisher exact: odds ratio {odds:.3f}, p = {p_value:.4f}")
        if p_value < 0.05:
            lines += [
                "    *** ANNOTATION MODE IS ASSOCIATED WITH PHENOTYPE ***",
                "    Portal annotations must not be used as features: the",
                "    pipeline that produced them is itself predictive of the",
                "    label. Our own independent extraction avoids this entirely.",
            ]
        else:
            lines += [
                "    No significant association at this sample size. That is",
                "    reassuring, not conclusive: n is small and the test is",
                "    underpowered. Re-run on the full cohort in M6.",
            ]
    lines.append("")
    lines.append("  Annotation mode against source database:")
    for mode, group in mode_table.groupby("tool_mode"):
        top = group["source_database"].value_counts().head(3)
        summary = ", ".join(f"{str(k)[:28]}={v}" for k, v in top.items())
        lines.append(f"    {str(mode):<6}: {summary}")
    lines += [
        "",
        "  Either way, the mode split is a reason to extract features",
        "  independently rather than consume the portal's: a feature matrix",
        "  should not be produced by two different procedures.",
        "",
    ]

    lines += ["SYSTEMATIC DIFFERENCES (never agreed on any assembly)", "-" * 72]
    if systematic_portal.empty and systematic_ours.empty:
        lines.append("  none -- every symbol was agreed on at least once")
    else:
        if not systematic_portal.empty:
            lines.append("  Called only by the portal, never by us:")
            for _, row in systematic_portal.iterrows():
                lines.append(
                    f"    {row['element_symbol']:<24} portal {int(row['n_portal']):>4}"
                )
        if not systematic_ours.empty:
            lines.append("  Called only by us, never by the portal:")
            for _, row in systematic_ours.iterrows():
                lines.append(
                    f"    {row['element_symbol']:<24} ours {int(row['n_ours']):>4}"
                )
        lines += [
            "",
            "  A symbol in these lists is a pipeline-level difference, not a",
            "  per-genome detection difference. Check first whether the symbol",
            "  exists in both reference catalogues before reading anything",
            "  biological into it.",
        ]
    lines.append("")

    lines += ["LARGEST PER-GENE DISAGREEMENTS", "-" * 72,
              f"  {'symbol':<24} {'portal':>7} {'ours':>7} {'both':>7} "
              f"{'p-only':>7} {'o-only':>7}"]
    for _, row in per_gene.head(25).iterrows():
        lines.append(
            f"  {row['element_symbol']:<24} {int(row['n_portal']):>7} "
            f"{int(row['n_ours']):>7} {int(row['n_both']):>7} "
            f"{int(row['n_portal_only']):>7} {int(row['n_ours_only']):>7}"
        )
    lines.append("")

    if absent:
        lines += [
            "ASSEMBLIES WITH NO PORTAL GENOTYPE ROWS",
            "-" * 72,
        ]
        for accession in absent:
            phenotype = manifest.set_index("assembly_id").at[accession, "phenotype"]
            lines.append(
                f"  {accession:<20} {phenotype:<12} "
                f"contigs={int(qc.at[accession, 'n_contigs_measured']):<6} "
                f"our AMR calls="
                f"{int(((ours['assembly_id'] == accession) & (ours['element_type'] == 'AMR')).sum())}"
            )
        lines += [
            "",
            "  These assemblies have a phenotype but no portal annotation. They",
            "  are exactly the isolates that phenotype_genotype_merged.parquet",
            "  silently drops, which is the selection bias documented in",
            "  assessment section 3.2. We annotated them ourselves, so they stay",
            "  in the cohort.",
            "",
        ]

    lines += [
        "CONCLUSIONS THAT MAY BE DRAWN",
        "-" * 72,
        "  * Our annotations are independently derived, from one pinned tool and",
        "    database, in one mode, over genomes we verified ourselves.",
        "  * The portal's annotations are not internally homogeneous in this",
        "    release (two mettannotator versions and modes).",
        "  * Agreement figures above quantify how much the choice of annotation",
        "    pipeline alone moves the feature matrix. That is a transferability",
        "    result in its own right and belongs in the limitations section.",
        "",
        "CONCLUSIONS THAT MAY NOT BE DRAWN",
        "-" * 72,
        "  * That either pipeline is more accurate. Neither was compared against",
        "    a truth set; there is no truth set here.",
        "  * That a gene we did not call is absent from the isolate.",
        "  * That the portal used AMRFinderPlus 4.0.23. The data does not say.",
        "",
        "NEXT STEP",
        "-" * 72,
        "M4: rule-based baseline from the tetracycline gene list already fixed",
        "in configs/amrfinder.yaml, evaluated before any ML model.",
    ]

    audit_path = PROJECT_ROOT / cfg["outputs"]["portal_audit"]
    audit_path.write_text("\n".join(lines) + "\n", encoding="utf-8")

    print(f"\nAbsent from portal   : {len(absent)}")
    for subtype in ("AMR", "POINT"):
        subset = comparison[
            (comparison["subtype"] == subtype) & comparison["in_portal_table"]
        ]
        if not subset.empty:
            identical = int((subset["n_portal_only"] + subset["n_ours_only"] == 0).sum())
            print(
                f"{subtype:<6}: median Jaccard {subset['jaccard'].median():.4f}, "
                f"identical {identical}/{len(subset)}, "
                f"portal-only {int(subset['n_portal_only'].sum())}, "
                f"ours-only {int(subset['n_ours_only'].sum())}"
            )
    print(
        f"\nWritten:\n  {out_csv}\n  {per_gene_path}\n  {audit_path}"
        f"\n  {portal_path}\n  {provenance_path}"
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
