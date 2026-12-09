"""
Integrity tests for accession verification and genome download (milestone M2).

These read the output files, so they run offline. Each skips if its inputs are
absent, so a fresh clone reports no false failures.

The checks here guard the one failure that would be both silent and fatal:
a phenotype label attached to the wrong genome. Everything downstream --
features, splits, calibration -- would run normally and produce confident,
wrong answers.

Usage (PowerShell, from the project root):
    .venv\\Scripts\\python.exe -m pytest tests -v
"""

from __future__ import annotations

import gzip
import hashlib
from pathlib import Path

import pandas as pd
import pytest
from Bio import SeqIO

ROOT = Path(__file__).resolve().parents[1]
META = ROOT / "data" / "metadata"
GENOMES = ROOT / "data" / "raw" / "genomes"

VERIFICATION = META / "accession_verification.csv"
PILOT = META / "pilot_manifest.tsv"
LEDGER = META / "download_ledger_pilot.csv"
COHORT = META / "cohort.csv"

# How many stored genomes to re-open and re-hash. Checking all 100 is slow for
# a test suite; a seeded sample catches systematic corruption.
SPOT_CHECK = 5

needs_verification = pytest.mark.skipif(
    not VERIFICATION.exists(),
    reason="run scripts/03_verify_accessions.py first",
)
needs_pilot = pytest.mark.skipif(
    not PILOT.exists(), reason="run scripts/04_prepare_pilot.py first"
)
needs_ledger = pytest.mark.skipif(
    not LEDGER.exists(), reason="run scripts/05_download_genomes.py first"
)


@pytest.fixture(scope="module")
def verification() -> pd.DataFrame:
    return pd.read_csv(VERIFICATION, dtype=str)


@pytest.fixture(scope="module")
def pilot() -> pd.DataFrame:
    return pd.read_csv(PILOT, sep="\t", dtype=str)


@pytest.fixture(scope="module")
def ledger() -> pd.DataFrame:
    return pd.read_csv(LEDGER)


# --- Verification --------------------------------------------------------

@needs_verification
def test_verification_covers_whole_cohort(verification):
    cohort = pd.read_csv(COHORT, dtype=str)
    assert set(cohort["assembly_id"]) <= set(verification["assembly_id"])


@needs_verification
def test_every_accession_has_a_verdict(verification):
    assert verification["verification"].notna().all()


@needs_verification
def test_ok_verdict_implies_all_underlying_checks_passed(verification):
    """'ok' must not be reachable while any individual check is failing."""
    ok = verification[verification["verification"].eq("ok")]
    assert ok["found_at_ncbi"].eq("True").all()
    assert ok["status_current"].eq("True").all()
    assert ok["biosample_matches"].eq("True").all()
    assert ok["organism_matches"].eq("True").all()


@needs_verification
def test_biosample_linkage_agrees_with_ncbi_for_usable_accessions(verification):
    """The worst silent failure: a label attached to the wrong genome."""
    ok = verification[verification["verification"].eq("ok")]
    mismatched = ok[
        ok["ncbi_biosample"].str.strip() != ok["biosample_id"].str.strip()
    ]
    assert mismatched.empty, (
        "accessions marked ok whose NCBI BioSample differs from the cohort's: "
        f"{mismatched['assembly_id'].tolist()[:5]}"
    )


# --- Pilot selection -----------------------------------------------------

@needs_pilot
def test_pilot_contains_only_verified_accessions(pilot, verification):
    verdicts = verification.set_index("assembly_id")["verification"]
    assert verdicts.reindex(pilot["assembly_id"]).eq("ok").all()


@needs_pilot
def test_pilot_has_both_classes_in_usable_proportion(pilot):
    counts = pilot["phenotype"].value_counts(normalize=True)
    assert len(counts) == 2
    assert counts.min() > 0.20, f"pilot too skewed: {counts.to_dict()}"


@needs_pilot
def test_pilot_spans_multiple_source_databases(pilot, verification):
    """Source correlates with lineage and label (assessment section 3.4), so a
    single-source pilot would not exercise the cohort's real diversity."""
    cohort = pd.read_csv(COHORT, dtype=str)
    merged = pilot.merge(cohort[["assembly_id", "source_database"]], on="assembly_id")
    assert merged["source_database"].nunique() >= 5


@needs_pilot
def test_pilot_includes_fragmentation_extremes(pilot):
    """QC thresholds cannot be calibrated on uniformly good assemblies."""
    reasons = pilot["pilot_reason"].fillna("")
    assert reasons.str.contains("most_fragmented").any()
    assert reasons.str.contains("least_fragmented").any()


@needs_pilot
def test_pilot_is_a_subset_of_the_cohort(pilot):
    cohort = pd.read_csv(COHORT, dtype=str)
    assert set(pilot["assembly_id"]) <= set(cohort["assembly_id"])
    # And labels must agree -- a relabelled pilot would be undetectable later.
    merged = pilot.merge(
        cohort[["assembly_id", "phenotype"]], on="assembly_id",
        suffixes=("_pilot", "_cohort"),
    )
    assert merged["phenotype_pilot"].equals(merged["phenotype_cohort"])


# --- Download ledger -----------------------------------------------------

@needs_ledger
def test_ledger_has_one_entry_per_pilot_accession(ledger, pilot):
    assert not ledger["assembly_id"].duplicated().any()
    assert set(ledger["assembly_id"]) == set(pilot["assembly_id"])


@needs_ledger
def test_every_ok_genome_exists_on_disk(ledger):
    for _, row in ledger[ledger["status"].eq("ok")].iterrows():
        assert (ROOT / row["path"]).exists(), f"missing file for {row['assembly_id']}"


@needs_ledger
def test_downloaded_length_matches_ncbi_declared_length(ledger):
    """The check that catches truncated downloads."""
    ok = ledger[ledger["status"].eq("ok")].dropna(
        subset=["total_length", "ncbi_declared_length"]
    )
    assert not ok.empty
    mismatched = ok[
        ok["total_length"].astype(float) != ok["ncbi_declared_length"].astype(float)
    ]
    assert mismatched.empty, mismatched["assembly_id"].tolist()[:5]


@needs_ledger
def test_no_genome_left_in_quarantine(ledger):
    """A quarantined genome must not sit in the genome directory where a later
    step could pick it up."""
    quarantine = GENOMES / "_quarantine"
    if quarantine.exists():
        assert not list(quarantine.glob("*.fna.gz")), (
            "quarantined genomes present; resolve or delete them before "
            "running feature extraction"
        )


@needs_ledger
def test_stored_genomes_match_recorded_checksums(ledger):
    """Proves the local copies have not changed since download."""
    sample = ledger[ledger["status"].eq("ok")].head(SPOT_CHECK)
    for _, row in sample.iterrows():
        path = ROOT / row["path"]
        digest = hashlib.sha256(path.read_bytes()).hexdigest()
        assert digest == row["sha256"], f"checksum changed for {row['assembly_id']}"


@needs_ledger
def test_stored_genomes_are_valid_gzipped_fasta(ledger):
    sample = ledger[ledger["status"].eq("ok")].head(SPOT_CHECK)
    for _, row in sample.iterrows():
        with gzip.open(ROOT / row["path"], "rt") as handle:
            records = list(SeqIO.parse(handle, "fasta"))
        assert records, f"no sequence records in {row['assembly_id']}"
        assert sum(len(r.seq) for r in records) == int(row["total_length"])


@needs_ledger
def test_genome_sizes_are_plausible_for_e_coli(ledger):
    """A genome far outside the expected range suggests contamination or the
    wrong organism, which gene detection would not reveal on its own."""
    ok = ledger[ledger["status"].eq("ok")]
    lengths = ok["total_length"].astype(float)
    assert lengths.between(3.5e6, 7.5e6).all(), (
        "implausible genome length(s): "
        f"{ok.loc[~lengths.between(3.5e6, 7.5e6), 'assembly_id'].tolist()[:5]}"
    )
