"""
Integrity tests for the cohort built by scripts/01_build_cohort.py.

These test the OUTPUT FILES, not the network, so they run offline and fast.
Run the builder first; if the outputs are absent the tests skip rather than
fail, so a fresh clone does not report false failures.

Why these exist: the project's scientific claim is methodological rigour. A
silent change in cohort composition -- a label leaking through, an isolate
counted twice, an exclusion that stops being reported -- would invalidate every
downstream result while leaving the pipeline apparently working. v1 of the
builder dropped conflicting-label isolates without reporting them, which is
exactly the class of defect these tests catch.

Usage (PowerShell, from the project root):
    .venv\\Scripts\\python.exe -m pytest tests -v
"""

from __future__ import annotations

from pathlib import Path

import pandas as pd
import pytest
import yaml

ROOT = Path(__file__).resolve().parents[1]
META = ROOT / "data" / "metadata"

COHORT = META / "cohort.csv"
EXCLUSIONS = META / "cohort_exclusions.csv"
MANIFEST = META / "assembly_manifest.tsv"
AUDIT = META / "cohort_audit.txt"

requires_outputs = pytest.mark.skipif(
    not COHORT.exists(),
    reason="cohort outputs absent; run scripts/01_build_cohort.py first",
)


@pytest.fixture(scope="module")
def cfg() -> dict:
    with (ROOT / "configs" / "cohort.yaml").open(encoding="utf-8") as fh:
        return yaml.safe_load(fh)


@pytest.fixture(scope="module")
def cohort() -> pd.DataFrame:
    return pd.read_csv(COHORT, dtype=str)


@pytest.fixture(scope="module")
def exclusions() -> pd.DataFrame:
    return pd.read_csv(EXCLUSIONS, dtype=str)


@pytest.fixture(scope="module")
def manifest() -> pd.DataFrame:
    return pd.read_csv(MANIFEST, sep="\t", dtype=str)


# --- Source-of-truth test: the reason this rebuild happened ---------------

def test_config_uses_unconditioned_phenotype_table(cfg):
    """Cohort membership must NOT come from the genotype-joined table.

    phenotype_genotype_merged.parquet retains 97.1% of resistant but only
    14.3% of susceptible isolates, conditioning membership on the predictor.
    See docs/00_project_assessment.md section 3.2.
    """
    assert cfg["source"]["table"] == "phenotype.parquet"
    assert "merged" not in cfg["source"]["table"]


# --- Structural integrity -------------------------------------------------

@requires_outputs
def test_no_missing_keys(cohort):
    for column in ("biosample_id", "assembly_id", "phenotype"):
        assert cohort[column].notna().all(), f"{column} has missing values"


@requires_outputs
def test_one_row_per_isolate(cohort):
    assert not cohort["assembly_id"].duplicated().any()
    assert not cohort["biosample_id"].duplicated().any()


@requires_outputs
def test_no_sample_assembly_crosslinks(cohort):
    """A biosample mapping to several assemblies, or vice versa, would make
    'one isolate' ill-defined and could leak the same genome across a split."""
    assert cohort.groupby("biosample_id")["assembly_id"].nunique().max() == 1
    assert cohort.groupby("assembly_id")["biosample_id"].nunique().max() == 1


@requires_outputs
def test_labels_are_binary_and_configured(cohort, cfg):
    sel = cfg["selection"]
    allowed = {sel["positive_label"], sel["negative_label"]}
    assert set(cohort["phenotype"].unique()) <= allowed


@requires_outputs
def test_excluded_labels_absent_from_cohort(cohort, cfg):
    for label in cfg["selection"]["excluded_labels"]:
        assert label not in set(cohort["phenotype"].unique())


@requires_outputs
def test_no_conflicting_labels_survived(cohort):
    assert cohort.groupby("assembly_id")["phenotype"].nunique().max() == 1


@requires_outputs
def test_accession_format(cohort):
    """Format only; existence at NCBI is verified separately (milestone M2)."""
    assert cohort["assembly_id"].str.match(r"^GC[AF]_\d+\.\d+$").all()


# --- Accounting: every input isolate has a home --------------------------

@requires_outputs
def test_every_exclusion_has_a_reason(exclusions):
    assert exclusions["exclusion_reason"].notna().all()
    assert (exclusions["exclusion_reason"].str.strip() != "").all()


@requires_outputs
def test_conflicting_label_isolates_are_reported_not_hidden(exclusions):
    """The 3,918 vs 3,917 discrepancy was caused by an unreported exclusion.

    Conflicting-label isolates are legitimately excluded, but they must appear
    in the ledger so the arithmetic can be traced.
    """
    reasons = exclusions["exclusion_reason"]
    conflicting = exclusions[reasons.str.startswith("conflicting")]
    assert len(conflicting) > 0, "no conflicting-label isolates reported"
    for _, row in conflicting.iterrows():
        assert "resistant" in row["label_set"]
        assert "susceptible" in row["label_set"]


@requires_outputs
def test_cohort_and_exclusions_are_disjoint(cohort, exclusions):
    overlap = set(cohort["assembly_id"]) & set(exclusions["assembly_id"].dropna())
    assert not overlap, f"isolates both included and excluded: {sorted(overlap)[:5]}"


@requires_outputs
def test_manifest_matches_cohort_exactly(cohort, manifest):
    """Downloading genomes for anything other than the cohort wastes days of
    work and risks processing isolates that were deliberately excluded."""
    assert len(manifest) == len(cohort)
    assert set(manifest["assembly_id"]) == set(cohort["assembly_id"])
    assert set(manifest["biosample_id"]) == set(cohort["biosample_id"])


@requires_outputs
def test_audit_reports_the_source_table_choice(cfg):
    """The audit must state which table defined membership, so a reader can
    tell a biased cohort from an unbiased one without reading the code."""
    text = AUDIT.read_text(encoding="utf-8")
    assert cfg["source"]["table"] in text
    assert "merged" in text.lower()


@requires_outputs
def test_audit_arithmetic_closes(cohort, exclusions):
    text = AUDIT.read_text(encoding="utf-8")
    groups = int(
        next(l for l in text.splitlines() if "Distinct (biosample" in l)
        .split(":")[1]
    )
    assert groups == len(cohort) + len(exclusions)


# --- Composition sanity --------------------------------------------------

@requires_outputs
def test_class_balance_is_not_the_biased_82_18(cohort):
    """A ~82% resistant cohort is the signature of the genotype-conditioned
    source. The unconditioned cohort should be far closer to balanced."""
    share = cohort["phenotype"].value_counts(normalize=True).max()
    assert share < 0.70, f"majority class {share:.1%}: biased source in use?"


@requires_outputs
def test_cohort_is_larger_than_the_merged_derived_one(cohort):
    """The merged-table cohort had 3,917 isolates. The unconditioned source
    should yield substantially more; a regression here means the source or the
    filters changed."""
    assert len(cohort) > 5000


@requires_outputs
@pytest.mark.parametrize(
    "column", ["source_database", "ast_standard", "typing_method", "measurements"]
)
def test_aggregated_columns_are_deterministically_ordered(cohort, column):
    """Multi-value columns must be sorted, which proves the underlying
    string_agg has an ORDER BY.

    Without it DuckDB's parallel aggregation emits these in arbitrary order, so
    two runs of the same pipeline on the same data produce different files.
    That silently breaks checksum-based reproducibility checks and fills git
    diffs with phantom changes.
    """
    multi = cohort[column].dropna()
    multi = multi[multi.str.contains(r"\|", regex=True)]
    if multi.empty:
        pytest.skip(f"no multi-value {column} entries")
    for value in multi:
        parts = [p.strip() for p in value.split("|")]
        assert parts == sorted(parts), f"{column} not ordered: {value!r}"


@requires_outputs
def test_provenance_metadata_present_for_stratification(cohort, cfg):
    """Source database and AST standard confound lineage with label
    (assessment section 3.4), so they must be available to stratify by."""
    assert cohort["source_database"].notna().all()
    for column in cfg["metadata"]["per_isolate"]:
        assert column in cohort.columns
