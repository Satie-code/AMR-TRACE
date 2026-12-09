"""
AMR-TRACE | Cohort Builder (v2)

Builds the binary resistant/susceptible cohort for one organism-antibiotic pair
from the EMBL-EBI AMR Portal phenotype table.

WHY v2 READS phenotype.parquet
------------------------------
v1 read phenotype_genotype_merged.parquet. That table is a join of the
phenotype and genotype tables, and the portal excludes any genome for which no
AMR annotation was found. Cohort membership was therefore conditioned on the
predictor: it retained 97.1% of resistant but only 14.3% of susceptible
isolates, inflating apparent class imbalance to 82/18 and distorting the
genotype-phenotype relationship the project sets out to study.

Reading the unconditioned phenotype table instead roughly doubles the cohort
and nearly balances the classes. See docs/00_project_assessment.md section 3.2.
The v1 outputs are preserved in git history at commit 9f86d87.

DESIGN RULES
------------
1. Every input row is accounted for. Included + excluded == input, with a named
   reason for every exclusion, written to a ledger. No silent drops: v1 dropped
   conflicting-label isolates via `WHERE phenotype_count = 1` without reporting
   them, which is what made the 3,918 vs 3,917 difference hard to trace.
2. Configuration lives in configs/cohort.yaml, not in this file.
3. Assay and provenance metadata are carried through, because resistance
   prevalence varies strongly by source database (assessment section 3.4).

Usage (PowerShell, from the project root):
    .venv\\Scripts\\python.exe scripts\\01_build_cohort.py
"""

from __future__ import annotations

import sys
from pathlib import Path

import duckdb
import pandas as pd
import yaml

PROJECT_ROOT = Path(__file__).resolve().parents[1]
CONFIG_PATH = PROJECT_ROOT / "configs" / "cohort.yaml"

# Exclusion reason codes, in the order they are applied. The first matching
# reason wins, so the order is part of the definition.
REASON_NO_BIOSAMPLE = "no_biosample_id"
REASON_NO_ASSEMBLY = "no_assembly_id"
REASON_NO_SIR_LABEL = "no_sir_label"
REASON_INTERMEDIATE = "intermediate_only"
REASON_CONFLICTING = "conflicting_resistant_and_susceptible"
REASON_MIXED_INTERMEDIATE = "mixed_binary_and_intermediate"
REASON_UNEXPECTED_LABEL = "unexpected_label_value"


def bounded_int(value, name: str, low: int, high: int) -> int:
    """Coerce a config value to an int within [low, high], or raise.

    Used for values that must be interpolated into SQL text because DuckDB
    cannot bind them (SET statements).
    """
    try:
        number = int(value)
    except (TypeError, ValueError) as exc:
        raise ValueError(
            f"configs/cohort.yaml: {name} must be an integer, got {value!r}"
        ) from exc
    if not low <= number <= high:
        raise ValueError(
            f"configs/cohort.yaml: {name} must be between {low} and {high}, "
            f"got {number}"
        )
    return number


def load_config() -> dict:
    with CONFIG_PATH.open(encoding="utf-8") as handle:
        return yaml.safe_load(handle)


def build_query(cfg: dict, url: str) -> tuple[str, dict]:
    """One row per (biosample, assembly) isolate, with its full label set.

    Grouping happens before any filtering on label or assembly so that every
    isolate -- including the ones that will be excluded -- appears exactly once
    in the result and can be written to the exclusion ledger with a reason.

    Returns (sql, named_parameters). Every value from the config is BOUND, never
    interpolated. Interpolating them would let a stray quote or typo in
    cohort.yaml silently change which isolates are selected instead of raising
    -- a wrong cohort that still looks like a successful run is the most
    expensive failure mode this pipeline has.
    """
    sel = cfg["selection"]
    params = {
        "url": url,
        "species": sel["species"],
        "antibiotic": sel["antibiotic"],
        "pos": sel["positive_label"],
        "neg": sel["negative_label"],
        "excluded": list(sel["excluded_labels"]),
    }

    sql = """
    WITH raw AS (
        SELECT
            NULLIF(TRIM(CAST(BioSample_ID AS VARCHAR)), '')  AS biosample_id,
            NULLIF(TRIM(CAST(assembly_ID AS VARCHAR)), '')   AS assembly_id,
            LOWER(NULLIF(TRIM(CAST(resistance_phenotype AS VARCHAR)), ''))
                                                             AS phenotype,
            CAST(database AS VARCHAR)                        AS source_database,
            CAST(ast_standard AS VARCHAR)                    AS ast_standard,
            CAST(laboratory_typing_method AS VARCHAR)        AS typing_method,
            -- CONCAT_WS returns '' when every part is NULL, which is
            -- indistinguishable from "not recorded" in a CSV; make it NULL.
            NULLIF(TRIM(CONCAT_WS(' ',
                CAST(measurement_sign AS VARCHAR),
                CAST(measurement AS VARCHAR),
                CAST(measurement_units AS VARCHAR))), '')     AS measurement,
            CAST(collection_year AS VARCHAR)                 AS collection_year,
            CAST(country AS VARCHAR)                         AS country,
            CAST(geographical_region AS VARCHAR)             AS geographical_region,
            CAST(isolation_source_category AS VARCHAR)       AS isolation_source_category,
            CAST(host AS VARCHAR)                            AS host
        FROM read_parquet($url)
        WHERE LOWER(TRIM(CAST(species AS VARCHAR))) = LOWER(TRIM($species))
          AND LOWER(TRIM(CAST(antibiotic_name AS VARCHAR)))
              = LOWER(TRIM($antibiotic))
    )
    SELECT
        biosample_id,
        assembly_id,
        COUNT(*)                                            AS n_rows,
        COUNT(*) FILTER (WHERE phenotype IS NULL)           AS n_rows_without_label,
        -- string_agg skips NULLs, so an isolate whose rows are all unlabelled
        -- yields NULL here and is caught by the no_sir_label reason.
        string_agg(DISTINCT phenotype, '+' ORDER BY phenotype) AS label_set,
        COUNT(DISTINCT phenotype)                           AS n_distinct_labels,
        COUNT(*) FILTER (WHERE phenotype = $pos)            AS n_rows_positive,
        COUNT(*) FILTER (WHERE phenotype = $neg)            AS n_rows_negative,
        COUNT(*) FILTER (WHERE list_contains($excluded, phenotype))
                                                            AS n_rows_excluded_label,
        -- ORDER BY is required, not cosmetic: without it DuckDB's parallel
        -- aggregation returns these in arbitrary order, so re-running the
        -- pipeline produces a different file and checksums cannot be used to
        -- verify reproducibility.
        string_agg(DISTINCT source_database, ' | '
                   ORDER BY source_database)                 AS source_database,
        string_agg(DISTINCT ast_standard, ' | '
                   ORDER BY ast_standard)                    AS ast_standard,
        string_agg(DISTINCT typing_method, ' | '
                   ORDER BY typing_method)                   AS typing_method,
        string_agg(DISTINCT measurement, ' | '
                   ORDER BY measurement)                     AS measurements,
        MAX(collection_year)                                AS collection_year,
        COUNT(DISTINCT collection_year)                     AS n_distinct_years,
        MAX(country)                                        AS country,
        COUNT(DISTINCT country)                             AS n_distinct_countries,
        MAX(geographical_region)                            AS geographical_region,
        MAX(isolation_source_category)                      AS isolation_source_category,
        MAX(host)                                           AS host
    FROM raw
    GROUP BY biosample_id, assembly_id
    ORDER BY biosample_id, assembly_id
    """
    return sql, params


def missing(value) -> bool:
    """True for None, NaN or blank. DuckDB NULLs arrive as NaN in object
    columns, so an `is None` test alone is not enough."""
    return value is None or pd.isna(value) or str(value).strip() == ""


def classify(row: pd.Series, cfg: dict) -> tuple[str | None, str | None]:
    """Return (phenotype, exclusion_reason); exactly one is not None."""
    sel = cfg["selection"]
    pos, neg = sel["positive_label"], sel["negative_label"]
    excluded = set(sel["excluded_labels"])

    if missing(row["biosample_id"]):
        return None, REASON_NO_BIOSAMPLE
    if sel["require_assembly_id"] and missing(row["assembly_id"]):
        return None, REASON_NO_ASSEMBLY

    label_set = row["label_set"]
    if missing(label_set):
        return None, REASON_NO_SIR_LABEL

    labels = set(str(label_set).split("+"))
    binary = labels & {pos, neg}
    other = labels - {pos, neg}

    if unexpected := other - excluded:
        # A label value the config does not know about. Fail loudly rather
        # than guess -- a new release could introduce new vocabulary.
        return None, f"{REASON_UNEXPECTED_LABEL}:{'/'.join(sorted(unexpected))}"

    if not binary:
        return None, REASON_INTERMEDIATE
    if len(binary) > 1:
        return None, REASON_CONFLICTING
    if other:
        return None, REASON_MIXED_INTERMEDIATE

    return binary.pop(), None


def main() -> int:
    cfg = load_config()
    src, sel, repro = cfg["source"], cfg["selection"], cfg["reproducibility"]

    url = f"{src['base_url']}/{src['release']}/{src['table']}"
    out = {k: PROJECT_ROOT / v for k, v in cfg["outputs"].items()}
    out["cohort"].parent.mkdir(parents=True, exist_ok=True)

    print("AMR-TRACE | Cohort Builder v2")
    print("=" * 72)
    print(f"Source table : {src['table']}  (release {src['release']})")
    print(f"Organism     : {sel['species']}")
    print(f"Antibiotic   : {sel['antibiotic']}")
    print(f"Task         : {sel['positive_label']} vs {sel['negative_label']}")
    print("\nReading remote Parquet (requires internet access)...")

    # DuckDB's SET does not accept bound parameters, so these values are
    # coerced to int and range-checked. int() raises on anything that is not a
    # number, which is the whole defence needed for a config-sourced value.
    http_settings = {
        "http_retries": (bounded_int(repro["http_retries"], "http_retries", 0, 100)),
        "http_retry_wait_ms": (
            bounded_int(repro["http_retry_wait_ms"], "http_retry_wait_ms", 0, 60_000)
        ),
        "http_timeout": (
            bounded_int(repro["http_timeout_s"], "http_timeout_s", 1, 3_600)
        ),
    }

    con = duckdb.connect()
    con.execute("SET enable_progress_bar = false")
    for setting, value in http_settings.items():
        con.execute(f"SET {setting} = {value:d}")
    try:
        sql, params = build_query(cfg, url)
        isolates = con.execute(sql, params).df()
        input_rows = con.execute(
            """SELECT COUNT(*) FROM read_parquet($url)
               WHERE LOWER(TRIM(CAST(species AS VARCHAR))) = LOWER(TRIM($species))
                 AND LOWER(TRIM(CAST(antibiotic_name AS VARCHAR)))
                     = LOWER(TRIM($antibiotic))""",
            {
                "url": url,
                "species": sel["species"],
                "antibiotic": sel["antibiotic"],
            },
        ).fetchone()[0]
    finally:
        con.close()

    if isolates.empty:
        raise RuntimeError(
            "No records matched. Check the release URL, species and antibiotic "
            "values in configs/cohort.yaml against the current release."
        )

    # --- Classify every isolate -------------------------------------------
    verdicts = isolates.apply(lambda r: classify(r, cfg), axis=1, result_type="expand")
    isolates["phenotype"] = verdicts[0]
    isolates["exclusion_reason"] = verdicts[1]

    cohort = isolates[isolates["exclusion_reason"].isna()].copy()
    excluded = isolates[isolates["exclusion_reason"].notna()].copy()

    # --- Arithmetic closure: this is the check v1 lacked -------------------
    n_in, n_ex, n_all = len(cohort), len(excluded), len(isolates)
    assert n_in + n_ex == n_all, f"isolate arithmetic broken: {n_in}+{n_ex}!={n_all}"
    rows_accounted = int(isolates["n_rows"].sum())
    assert rows_accounted == input_rows, (
        f"row arithmetic broken: grouped {rows_accounted} != input {input_rows}"
    )

    # --- Integrity checks -------------------------------------------------
    multi_assembly = (
        cohort.groupby("biosample_id")["assembly_id"].nunique().gt(1).sum()
    )
    multi_sample = (
        cohort.groupby("assembly_id")["biosample_id"].nunique().gt(1).sum()
    )
    if cohort["assembly_id"].duplicated().any():
        raise RuntimeError("An assembly accession appears more than once.")
    if cohort.groupby("assembly_id")["phenotype"].nunique().gt(1).any():
        raise RuntimeError("Conflicting phenotype labels survived classification.")

    inconsistent_years = int(cohort["n_distinct_years"].gt(1).sum())
    inconsistent_countries = int(cohort["n_distinct_countries"].gt(1).sum())
    mixed_unlabelled = int(cohort["n_rows_without_label"].gt(0).sum())

    # --- Write outputs ----------------------------------------------------
    cohort_cols = [
        "biosample_id", "assembly_id", "phenotype",
        "n_rows", "n_rows_positive", "n_rows_negative", "n_rows_without_label",
        "source_database", "ast_standard", "typing_method", "measurements",
        "collection_year", "country", "geographical_region",
        "isolation_source_category", "host",
    ]
    cohort[cohort_cols].to_csv(out["cohort"], index=False)

    excluded[[
        "biosample_id", "assembly_id", "exclusion_reason",
        "label_set", "n_rows", "n_rows_without_label", "source_database",
    ]].sort_values(["exclusion_reason", "biosample_id"]).to_csv(
        out["exclusions"], index=False
    )

    cohort[["biosample_id", "assembly_id"]].to_csv(
        out["manifest"], sep="\t", index=False
    )

    # --- Audit ------------------------------------------------------------
    counts = cohort["phenotype"].value_counts()
    pos, neg = sel["positive_label"], sel["negative_label"]
    n_pos, n_neg = int(counts.get(pos, 0)), int(counts.get(neg, 0))
    reasons = excluded["exclusion_reason"].value_counts()

    audit: list[str] = [
        "AMR-TRACE COHORT AUDIT (v2)",
        "=" * 72,
        f"Organism            : {sel['species']}",
        f"Antibiotic          : {sel['antibiotic']}",
        f"Source release      : {src['release']}",
        f"Source table        : {src['table']}",
        "",
        "SOURCE TABLE CHOICE",
        "-" * 72,
        "Cohort membership is defined from the UNCONDITIONED phenotype table.",
        "phenotype_genotype_merged.parquet was NOT used, because the portal",
        "excludes genomes without AMR annotations from it, which conditions",
        "membership on the predictor and discards ~86% of susceptible",
        "isolates. See docs/00_project_assessment.md section 3.2.",
        "",
        "RECORD ACCOUNTING",
        "-" * 72,
        f"Input phenotype rows                 : {input_rows}",
        f"Distinct (biosample, assembly) groups: {n_all}",
        f"  included in cohort                 : {n_in}",
        f"  excluded                           : {n_ex}",
        "",
        "EXCLUSIONS BY REASON",
        "-" * 72,
    ]
    for reason, count in reasons.items():
        audit.append(f"  {reason:<42}: {count}")
    audit += [
        "",
        f"  (ledger: {out['exclusions'].relative_to(PROJECT_ROOT)})",
        "",
        "COHORT COMPOSITION",
        "-" * 72,
        f"{pos.capitalize():<20}: {n_pos:>6}  ({100 * n_pos / n_in:.1f}%)",
        f"{neg.capitalize():<20}: {n_neg:>6}  ({100 * n_neg / n_in:.1f}%)",
        f"{'Total':<20}: {n_in:>6}",
        "",
        "INTEGRITY CHECKS",
        "-" * 72,
        f"Unique BioSample IDs                      : {cohort['biosample_id'].nunique()}",
        f"Unique assembly IDs                       : {cohort['assembly_id'].nunique()}",
        f"Samples linked to multiple assemblies     : {multi_assembly}",
        f"Assemblies linked to multiple samples     : {multi_sample}",
        f"Isolates with inconsistent collection_year: {inconsistent_years}",
        f"Isolates with inconsistent country        : {inconsistent_countries}",
        f"Isolates with some unlabelled rows        : {mixed_unlabelled}",
        "",
        "DATA QUALITY NOTES",
        "-" * 72,
        "- Labels are pooled from heterogeneous sources (NARMS, PATRIC,",
        "  NCBI_antibiogram, NDARO, CDC, COMPARE, CABBAGE literature data)",
        "  whose resistance prevalence ranges from ~17% to ~64%. Source and",
        "  AST standard correlate with both lineage and label, so stratify",
        "  results by them and report the confounding.",
        "- Many isolates have no ast_standard recorded.",
        "- Assembly accessions here are FORMAT-checked only by script 02.",
        "  Existence and retrievability at NCBI are unverified.",
        "- No genome has been downloaded, QC'd or feature-extracted yet.",
        "- Isolates excluded as no_sir_label mostly DO carry an MIC value.",
        "  Recovering them by applying CLSI/EUCAST breakpoints is a deliberate",
        "  labelling decision deferred to after V0.2 (roadmap, Decision 2).",
        "",
        "NEXT STEP",
        "-" * 72,
        "scripts/02_validate_assemblies.py, then accession verification and a",
        "stratified pilot download (roadmap milestone M2).",
    ]
    out["audit"].write_text("\n".join(audit) + "\n", encoding="utf-8")

    # --- Console summary --------------------------------------------------
    print(f"\nInput phenotype rows : {input_rows}")
    print(f"Isolate groups       : {n_all}")
    print(f"  included           : {n_in}")
    print(f"  excluded           : {n_ex}")
    print("\nExclusions by reason:")
    for reason, count in reasons.items():
        print(f"  {reason:<42}: {count}")
    print("\nCohort composition:")
    print(f"  {pos:<12}: {n_pos:>6}  ({100 * n_pos / n_in:.1f}%)")
    print(f"  {neg:<12}: {n_neg:>6}  ({100 * n_neg / n_in:.1f}%)")
    print(f"  {'total':<12}: {n_in:>6}")
    print("\nIntegrity:")
    print(f"  samples with multiple assemblies : {multi_assembly}")
    print(f"  assemblies with multiple samples : {multi_sample}")
    print("\nFiles written:")
    for key in ("cohort", "exclusions", "manifest", "audit"):
        print(f"  {key:<11}: {out[key]}")
    print("\nArithmetic closes: included + excluded == isolate groups,")
    print("and grouped rows == input rows.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
