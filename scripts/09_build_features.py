"""
AMR-TRACE | Isolate-level feature matrix (milestone M3, part 4)

Turns the per-genome AMRFinderPlus outputs into one isolate-level matrix with
three separately labelled feature blocks, plus a dictionary describing every
column.

WHAT A ZERO MEANS
-----------------
A zero in blocks A and B means "not detected by AMRFinderPlus 4.0.23 with
database 2025-07-16.1, in translated-nucleotide mode, at the configured
thresholds". It does NOT mean the gene is absent from the isolate. Detection
depends on assembly quality, on the reference catalogue's contents, and on
the coverage and identity cutoffs; a gene split across two contig ends can
fail every one of them while being physically present.

This matters beyond pedantry. If a zero is read as absence, then a model that
has learned "fragmented assembly -> fewer genes detected -> predicted
susceptible" looks like a model that has learned biology. Block C exists so
that this confound can be measured rather than assumed away.

THE THREE BLOCKS
----------------
  A_gene_<symbol>   acquired AMR determinants   (element_type AMR, subtype AMR)
  B_point_<symbol>  resistance point mutations  (element_type AMR, subtype POINT)
  C_qc_<metric>     assembly QC covariates      (from script 08)

Columns prefixed M_ are metadata carried for stratification and must never be
used as features: source database correlates with both lineage and label.

Stress and virulence elements are written to the long table so that excluding
them is auditable, and are not included in any block.

Usage (PowerShell, from the project root):
    .venv\\Scripts\\python.exe scripts\\09_build_features.py --manifest pilot
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import pandas as pd
import yaml

PROJECT_ROOT = Path(__file__).resolve().parents[1]
CONFIG_PATH = PROJECT_ROOT / "configs" / "amrfinder.yaml"
COHORT = PROJECT_ROOT / "data" / "metadata" / "cohort.csv"

MANIFESTS = {
    "pilot": PROJECT_ROOT / "data" / "metadata" / "pilot_manifest.tsv",
    "full": PROJECT_ROOT / "data" / "metadata" / "assembly_manifest.tsv",
}

# AMRFinderPlus 4.0 nucleotide-mode output columns we keep. The tool writes
# more; these are the ones with analytic meaning here.
KEEP_COLUMNS = {
    "Contig id": "contig",
    "Start": "start",
    "Stop": "stop",
    "Strand": "strand",
    "Element symbol": "element_symbol",
    "Element name": "element_name",
    "Scope": "scope",
    "Type": "element_type",
    "Subtype": "element_subtype",
    "Class": "drug_class",
    "Subclass": "drug_subclass",
    "Method": "method",
    "% Coverage of reference": "coverage",
    "% Identity to reference": "identity",
    "Closest reference accession": "reference_accession",
}

QC_NUMERIC = [
    "total_length",
    "n_records",
    "n_contigs_measured",
    "contig_n50_measured",
    "contig_n90_measured",
    "largest_contig",
    "gc_percent",
    "n_ambiguous",
    "ambiguous_fraction",
    "n_gaps",
]

METADATA_COLUMNS = ["source_database", "collection_year", "country"]


def read_annotations(raw_dir: Path, accessions: list[str]) -> pd.DataFrame:
    """Read every per-genome TSV into one long table.

    A genome with a header line and no data rows contributes no rows but is
    NOT an error: it is a genome in which no elements were reported. Script
    07 has already established that every genome produced an output file, so
    absence of rows here is a result, not a gap.
    """
    frames: list[pd.DataFrame] = []
    empty: list[str] = []
    unreadable: list[str] = []

    for accession in accessions:
        path = raw_dir / f"{accession}.tsv"
        if not path.exists():
            unreadable.append(accession)
            continue
        try:
            frame = pd.read_csv(path, sep="\t", dtype=str)
        except pd.errors.EmptyDataError:
            unreadable.append(accession)
            continue
        if frame.empty:
            empty.append(accession)
            continue
        missing = [c for c in KEEP_COLUMNS if c not in frame.columns]
        if missing:
            raise SystemExit(
                f"ERROR: {path.name} is missing expected column(s) {missing}.\n"
                "The AMRFinderPlus output format differs from what this script\n"
                "parses. Check the tool version in "
                "configs/amrfinder_versions.lock.json before changing anything."
            )
        frame = frame[list(KEEP_COLUMNS)].rename(columns=KEEP_COLUMNS)
        frame.insert(0, "assembly_id", accession)
        frames.append(frame)

    if unreadable:
        raise SystemExit(
            f"ERROR: {len(unreadable)} annotation file(s) are missing or "
            f"unreadable, e.g. {unreadable[:5]}.\n"
            "Re-run scripts/07_run_amrfinder.py. An unreadable annotation is\n"
            "not an isolate without AMR genes."
        )

    long = pd.concat(frames, ignore_index=True) if frames else pd.DataFrame(
        columns=["assembly_id", *KEEP_COLUMNS.values()]
    )
    long.attrs["genomes_with_no_elements"] = empty
    for column in ("coverage", "identity", "start", "stop"):
        if column in long.columns:
            long[column] = pd.to_numeric(long[column], errors="coerce")
    return long


def build_block(
    long: pd.DataFrame,
    accessions: list[str],
    subtype: str,
    prefix: str,
    partial_methods: list[str],
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """One binary column per element symbol, plus a per-symbol summary.

    Presence/absence, not copy number. A second copy of tet(A) does not make
    an isolate twice as resistant in a binary task, and copy number is far
    more sensitive to assembly fragmentation than presence is. Counts remain
    available in the long table for anyone who wants to revisit this.
    """
    subset = long[(long["element_type"] == "AMR") & (long["element_subtype"] == subtype)]
    subset = subset[subset["assembly_id"].isin(accessions)]

    matrix = pd.DataFrame(index=pd.Index(accessions, name="assembly_id"))
    if subset.empty:
        return matrix, pd.DataFrame(
            columns=["element_symbol", "n_isolates", "prevalence", "element_name",
                     "drug_class", "drug_subclass", "median_coverage", "median_identity"]
        )

    presence = (
        subset.assign(present=1)
        .pivot_table(
            index="assembly_id",
            columns="element_symbol",
            values="present",
            aggfunc="max",
            fill_value=0,
        )
        .reindex(accessions, fill_value=0)
        .astype("int8")
    )
    presence.index.name = "assembly_id"

    # A call made by a partial or disrupted method found the determinant but
    # not intact: running off a contig end, or carrying an internal stop. The
    # share of such calls per feature is recorded so that a feature resting
    # mostly on fragments is identifiable, rather than looking identical to
    # one backed by complete, exact matches.
    subset = subset.assign(
        is_partial=subset["method"].astype(str).isin(partial_methods)
    )
    complete_isolates = (
        subset[~subset["is_partial"]].groupby("element_symbol")["assembly_id"].nunique()
    )

    summary = (
        subset.groupby("element_symbol")
        .agg(
            n_isolates=("assembly_id", "nunique"),
            n_hits=("assembly_id", "size"),
            n_partial_hits=("is_partial", "sum"),
            element_name=("element_name", "first"),
            drug_class=("drug_class", "first"),
            drug_subclass=("drug_subclass", "first"),
            median_coverage=("coverage", "median"),
            median_identity=("identity", "median"),
        )
        .reset_index()
    )
    summary["n_isolates_complete_evidence"] = (
        summary["element_symbol"].map(complete_isolates).fillna(0).astype(int)
    )
    summary["n_isolates_partial_only"] = (
        summary["n_isolates"] - summary["n_isolates_complete_evidence"]
    )
    summary["prevalence"] = summary["n_isolates"] / len(accessions)
    summary["block"] = prefix

    presence.columns = [f"{prefix}{symbol}" for symbol in presence.columns]
    return presence, summary


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--manifest", choices=sorted(MANIFESTS), default="pilot")
    parser.add_argument(
        "--min-isolate-count",
        type=int,
        default=None,
        help="override features.min_isolate_count from the config",
    )
    args = parser.parse_args()

    with CONFIG_PATH.open(encoding="utf-8") as handle:
        cfg = yaml.safe_load(handle)

    raw_dir = PROJECT_ROOT / cfg["outputs"]["annotations_dir"]
    qc_path = PROJECT_ROOT / cfg["outputs"]["qc_table"].format(
        manifest=args.manifest)
    lock_path = PROJECT_ROOT / cfg["outputs"]["version_lock"]

    for required in (raw_dir, qc_path, lock_path):
        if not required.exists():
            print(f"ERROR: {required} does not exist.", file=sys.stderr)
            print("Run scripts 06, 07 and 08 first.", file=sys.stderr)
            return 2

    with lock_path.open(encoding="utf-8") as handle:
        lock = json.load(handle)

    manifest = pd.read_csv(MANIFESTS[args.manifest], sep="\t", dtype=str)
    qc = pd.read_csv(qc_path)
    cohort = pd.read_csv(COHORT, dtype=str)

    min_count = (
        args.min_isolate_count
        if args.min_isolate_count is not None
        else int(cfg["features"]["min_isolate_count"])
    )
    exclude_failures = bool(cfg["qc"]["exclude_failures"])

    print("AMR-TRACE | Feature matrix")
    print("=" * 72)
    print(f"Manifest     : {args.manifest} ({len(manifest)} genomes)")
    print(f"Tool         : AMRFinderPlus {lock['amrfinder']['version']} / "
          f"db {lock['database']['version']}")

    all_accessions = manifest["assembly_id"].tolist()
    long = read_annotations(raw_dir, all_accessions)
    no_elements = long.attrs.get("genomes_with_no_elements", [])

    out_long = PROJECT_ROOT / cfg["outputs"]["features_long"].format(
        manifest=args.manifest)
    out_long.parent.mkdir(parents=True, exist_ok=True)
    long.sort_values(["assembly_id", "contig", "start"]).to_csv(
        out_long, index=False, lineterminator="\n"
    )

    # ---- QC gate ----------------------------------------------------------
    qc_lookup = qc.set_index("assembly_id")
    if exclude_failures:
        kept = [a for a in all_accessions if bool(qc_lookup.at[a, "qc_pass"])]
    else:
        kept = all_accessions
    dropped = [a for a in all_accessions if a not in set(kept)]

    # ---- Blocks ----------------------------------------------------------
    partial_methods = list(cfg["features"]["partial_methods"])
    block_a, summary_a = build_block(
        long, kept, cfg["features"]["block_a_subtype"], "A_gene_", partial_methods
    )
    block_b, summary_b = build_block(
        long, kept, cfg["features"]["block_b_subtype"], "B_point_", partial_methods
    )

    # Rare-feature filter, applied after the QC gate so prevalence is counted
    # over the isolates that are actually modelled.
    def rare(block: pd.DataFrame) -> list[str]:
        return [c for c in block.columns if int(block[c].sum()) < min_count]

    rare_a, rare_b = rare(block_a), rare(block_b)
    block_a_kept = block_a.drop(columns=rare_a)
    block_b_kept = block_b.drop(columns=rare_b)

    block_c = (
        qc_lookup.loc[kept, QC_NUMERIC]
        .rename(columns={c: f"C_qc_{c}" for c in QC_NUMERIC})
        .astype("float64")
    )
    block_c["C_qc_assembly_level"] = qc_lookup.loc[kept, "ncbi_level"].values

    labels = manifest.set_index("assembly_id").loc[kept, ["biosample_id", "phenotype"]]
    metadata = (
        cohort.set_index("assembly_id")
        .reindex(kept)[METADATA_COLUMNS]
        .rename(columns={c: f"M_{c}" for c in METADATA_COLUMNS})
    )

    matrix = pd.concat(
        [labels, metadata, block_a_kept, block_b_kept, block_c], axis=1
    )
    matrix.index.name = "assembly_id"
    matrix = matrix.reset_index()

    out_matrix = PROJECT_ROOT / cfg["outputs"]["feature_matrix"].format(
        manifest=args.manifest)
    out_matrix.parent.mkdir(parents=True, exist_ok=True)
    matrix.to_csv(out_matrix, index=False, lineterminator="\n")

    # ---- Dictionary -------------------------------------------------------
    entries: list[dict] = []
    for column in ["assembly_id", "biosample_id"]:
        entries.append({"column": column, "block": "identifier", "description": column})
    entries.append(
        {"column": "phenotype", "block": "label",
         "description": "tetracycline resistant/susceptible, from the AMR Portal phenotype table"}
    )
    for column in metadata.columns:
        entries.append({
            "column": column, "block": "metadata",
            "description": "stratification only; NOT a feature (source correlates with lineage and label)",
        })

    for summary, block, prefix in (
        (summary_a, "A: acquired AMR gene", "A_gene_"),
        (summary_b, "B: resistance point mutation", "B_point_"),
    ):
        for _, row in summary.iterrows():
            column = f"{prefix}{row['element_symbol']}"
            entries.append({
                "column": column,
                "block": block,
                "element_symbol": row["element_symbol"],
                "element_name": row["element_name"],
                "drug_class": row["drug_class"],
                "drug_subclass": row["drug_subclass"],
                "n_isolates": int(row["n_isolates"]),
                "prevalence": round(float(row["prevalence"]), 6),
                "median_coverage": row["median_coverage"],
                "median_identity": row["median_identity"],
                "n_partial_hits": int(row["n_partial_hits"]),
                "n_isolates_partial_only": int(row["n_isolates_partial_only"]),
                "included": column in matrix.columns,
                "excluded_reason": "" if column in matrix.columns
                                   else f"detected in <{min_count} isolates",
                "description": "1 = detected by AMRFinderPlus; 0 = NOT DETECTED, which is not the same as absent",
            })

    for column in block_c.columns:
        entries.append({
            "column": column, "block": "C: assembly QC covariate",
            "included": True,
            "description": "measured from the downloaded FASTA by scripts/08_assembly_qc.py; "
                           "present so that detection-vs-quality confounding can be tested",
        })

    dictionary = pd.DataFrame(entries)
    out_dict = PROJECT_ROOT / cfg["outputs"]["feature_dictionary"]
    dictionary.to_csv(out_dict, index=False, lineterminator="\n")

    # ---- Does fragmentation cost detections? -----------------------------
    # The evidence base for the QC threshold, measured rather than asserted.
    # Two different counts, because they answer different questions:
    #   rows     -- how many hits the tool reported
    #   distinct -- how many distinct element symbols, i.e. how many FEATURES
    #
    # They diverge in exactly the assemblies at issue. In nucleotide mode a
    # determinant interrupted by a contig boundary can be reported as two
    # partial hits, so row counts rise with fragmentation for a reason that
    # has nothing to do with gene content. Only the distinct count says
    # whether fragmentation costs features, so that is the one the QC
    # threshold must be judged against.
    amr = long[long["element_type"] == "AMR"]
    rows_per_genome = amr.groupby("assembly_id").size().reindex(
        all_accessions, fill_value=0
    )
    distinct_per_genome = amr.groupby("assembly_id")["element_symbol"].nunique().reindex(
        all_accessions, fill_value=0
    )
    frag = pd.DataFrame({
        "n_amr_rows": rows_per_genome,
        "n_amr_distinct": distinct_per_genome,
        "qc_pass": qc_lookup.loc[all_accessions, "qc_pass"].values,
        "contigs": qc_lookup.loc[all_accessions, "n_contigs_measured"].values,
        "phenotype": manifest.set_index("assembly_id").loc[all_accessions, "phenotype"].values,
    })
    frag["duplication"] = frag["n_amr_rows"] - frag["n_amr_distinct"]
    spearman = frag["n_amr_distinct"].corr(frag["contigs"], method="spearman")
    spearman_rows = frag["n_amr_rows"].corr(frag["contigs"], method="spearman")
    spearman_dup = frag["duplication"].corr(frag["contigs"], method="spearman")

    counts_a = block_a_kept.sum().sort_values(ascending=False)
    counts_b = block_b_kept.sum().sort_values(ascending=False)

    lines = [
        "AMR-TRACE | FEATURE MATRIX AUDIT",
        "=" * 72,
        f"Manifest            : {args.manifest}",
        f"AMRFinderPlus       : {lock['amrfinder']['version']}",
        f"Database            : {lock['database']['version']}",
        f"Genomes annotated   : {len(all_accessions)}",
        f"Genomes in matrix   : {len(kept)}",
        f"Excluded by QC gate : {len(dropped)} "
        f"({'enforced' if exclude_failures else 'NOT enforced'})",
        f"Rare-feature cutoff : detected in >= {min_count} isolate(s)",
        "",
        "BLOCK SIZES",
        "-" * 72,
        f"  A  acquired AMR genes      : {block_a_kept.shape[1]:>4} kept, "
        f"{len(rare_a):>4} dropped as rare",
        f"  B  point mutations         : {block_b_kept.shape[1]:>4} kept, "
        f"{len(rare_b):>4} dropped as rare",
        f"  C  QC covariates           : {block_c.shape[1]:>4}",
        f"  metadata (not features)    : {len(metadata.columns):>4}",
        f"  total matrix columns       : {matrix.shape[1]:>4}",
        "",
        "WHAT A ZERO MEANS",
        "-" * 72,
        "Not detected by this tool, database, mode and threshold -- not absent.",
        "Detection depends on assembly contiguity, so blocks A and B are not",
        "independent of block C. That dependence is measured below and must be",
        "tested again in the model, not assumed to be negligible.",
        "",
        "DETECTION VERSUS FRAGMENTATION",
        "-" * 72,
        f"  Over all {len(frag)} annotated genomes, Spearman rho against contig count:",
        f"    distinct AMR symbols (= features) : {spearman:+.4f}",
        f"    AMR hit rows reported             : {spearman_rows:+.4f}",
        f"    duplicated rows (rows - distinct) : {spearman_dup:+.4f}",
        "",
        "  Row counts and feature counts must not be confused. A determinant",
        "  interrupted by a contig boundary can be reported as two partial hits,",
        "  which raises the row count in fragmented assemblies without adding a",
        "  single feature. Only the distinct count bears on whether the QC",
        "  threshold protects the feature matrix.",
        "",
    ]

    for label, group in frag.groupby("qc_pass"):
        state = "passed QC" if label else "failed QC"
        lines.append(
            f"  {state:<12}: n={len(group):<4} "
            f"median distinct {group['n_amr_distinct'].median():>6.1f}  "
            f"median rows {group['n_amr_rows'].median():>6.1f}  "
            f"median duplicated {group['duplication'].median():>5.1f}  "
            f"median contigs {group['contigs'].median():>8.0f}"
        )
    lines += [
        "",
        "  Reading this: a clearly NEGATIVE rho for distinct symbols would mean",
        "  fragmentation costs features, and the QC gate would be protecting the",
        "  matrix. A rho near zero means the gate is discarding genomes without",
        "  a measured benefit -- which matters here, because QC failure is not",
        f"  phenotype-neutral (see "
        f"{cfg['outputs']['qc_audit'].format(manifest=args.manifest)}).",
        "",
        "GENOMES WITH NO ELEMENTS REPORTED AT ALL",
        "-" * 72,
        f"  {len(no_elements)} genome(s): {no_elements if no_elements else 'none'}",
        "  (header present, no data rows -- a result, not a failed run)",
        "",
    ]

    if dropped:
        lines += ["EXCLUDED BY THE QC GATE", "-" * 72]
        for accession in dropped:
            lines.append(
                f"  {accession:<20} {qc_lookup.at[accession, 'qc_fail_reasons']}"
            )
        lines.append("")

    lines += ["BLOCK A: MOST PREVALENT ACQUIRED GENES", "-" * 72]
    for column, count in counts_a.head(20).items():
        symbol = column.removeprefix("A_gene_")
        row = summary_a[summary_a["element_symbol"] == symbol]
        subclass = row["drug_subclass"].iloc[0] if len(row) else ""
        lines.append(
            f"  {column:<34} {int(count):>4} / {len(kept)}  {str(subclass)[:28]}"
        )
    lines.append("")

    lines += ["BLOCK B: POINT MUTATIONS", "-" * 72]
    for column, count in counts_b.items():
        lines.append(f"  {column:<34} {int(count):>4} / {len(kept)}")
    lines.append("")

    # ---- partial and disrupted calls -------------------------------------
    amr_kept = amr[amr["assembly_id"].isin(kept)]
    partial_rows = amr_kept[amr_kept["method"].astype(str).isin(partial_methods)]
    partial_only = pd.concat([summary_a, summary_b])
    partial_only = partial_only[partial_only["n_isolates_partial_only"] > 0]

    lines += [
        "PARTIAL AND DISRUPTED CALLS",
        "-" * 72,
        f"  Methods treated as incomplete: {', '.join(partial_methods)}",
        f"  Such calls: {len(partial_rows)} of {len(amr_kept)} AMR rows "
        f"({100 * len(partial_rows) / len(amr_kept):.1f}%) "
        f"across {partial_rows['element_symbol'].nunique()} symbols",
        f"  Counted as present: {bool(cfg['features']['count_partial_as_present'])}",
        "",
        "  A call by one of these methods found the determinant but not intact:",
        "  running off a contig end, or carrying an internal stop codon. Whether",
        "  that counts as 'the gene is present' is a judgement, not a fact, so",
        "  the features that depend on it are listed rather than left implicit.",
        "",
    ]
    if partial_only.empty:
        lines += ["  No feature rests only on partial evidence.", ""]
    else:
        lines.append("  Features with isolates whose ONLY evidence is partial:")
        for _, row in partial_only.sort_values(
            "n_isolates_partial_only", ascending=False
        ).iterrows():
            lines.append(
                f"    {row['element_symbol']:<24} "
                f"{int(row['n_isolates_partial_only']):>3} of "
                f"{int(row['n_isolates']):>3} isolate(s), "
                f"median coverage {row['median_coverage']:.1f}%"
            )
        lines.append("")

    tet_subclass = cfg["features"]["tetracycline_subclass"]
    tet_rows = amr_kept[
        amr_kept["drug_subclass"].astype(str).str.upper() == tet_subclass
    ]
    if tet_rows.empty:
        tet_verdict = "  No tetracycline-subclass calls in the matrix."
    else:
        tet_partial = tet_rows.groupby("assembly_id")["method"].apply(
            lambda methods: bool(methods.astype(str).isin(partial_methods).all())
        )
        n_partial_only = int(tet_partial.sum())
        tet_verdict = (
            f"  Of {len(tet_partial)} isolates in the matrix with a "
            f"tetracycline-subclass call, {n_partial_only} rest only on partial\n"
            f"  evidence."
            + (
                " The target features and the M4 baseline are therefore\n"
                "  unaffected by how partial calls are treated."
                if n_partial_only == 0
                else " These isolates' tetracycline status DOES depend on how\n"
                "  partial calls are treated, so the M4 baseline must be reported\n"
                "  both ways."
            )
        )
    lines += [
        "  EFFECT ON THE TARGET GENES (the one that matters here):",
        tet_verdict,
        "",
    ]

    tet = summary_a[summary_a["drug_subclass"].astype(str).str.upper() == tet_subclass]
    lines += [
        f"TETRACYCLINE-SUBCLASS GENES DETECTED (subclass == {tet_subclass})",
        "-" * 72,
    ]
    if tet.empty:
        lines.append("  none")
    else:
        for _, row in tet.sort_values("n_isolates", ascending=False).iterrows():
            lines.append(
                f"  {row['element_symbol']:<20} {int(row['n_isolates']):>4} / {len(kept)}"
            )
    lines += [
        "",
        "  These are the inputs to the M4 rule-based baseline. The baseline must",
        "  take its gene list from configs/amrfinder.yaml, which was written",
        "  before any model was fitted.",
        "",
        "NEXT STEP",
        "-" * 72,
        f"scripts/10_compare_portal.py --manifest {args.manifest}",
    ]

    audit_path = out_matrix.with_name(out_matrix.stem + "_audit.txt")
    audit_path.write_text("\n".join(lines) + "\n", encoding="utf-8")

    print(f"Annotated    : {len(all_accessions)} genomes, {len(long)} element rows")
    print(f"QC gate      : {len(kept)} kept, {len(dropped)} excluded")
    print(f"Block A      : {block_a_kept.shape[1]} genes ({len(rare_a)} dropped as rare)")
    print(f"Block B      : {block_b_kept.shape[1]} point mutations ({len(rare_b)} dropped as rare)")
    print(f"Block C      : {block_c.shape[1]} QC covariates")
    print(f"Matrix       : {matrix.shape[0]} x {matrix.shape[1]}")
    print(f"rho(distinct AMR symbols, contigs) = {spearman:+.4f}  "
          f"(rows: {spearman_rows:+.4f}, duplicated rows: {spearman_dup:+.4f})")
    print(f"\nWritten:\n  {out_long}\n  {out_matrix}\n  {out_dict}\n  {audit_path}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
