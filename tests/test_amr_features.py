"""
AMR-TRACE | Tests for milestone M3: QC and independent AMR feature extraction

These tests check the properties that, if violated, would produce a feature
matrix that still looks usable. Anything that fails loudly on its own does
not need a test here; anything that fails silently does.

The ones that matter most:

* test_fast_fasta_parser_agrees_with_biopython -- scripts/08 uses hand-rolled
  byte counting for speed, because M6 runs it over 8,170 genomes. This pins
  it against an independent implementation so the fast path cannot drift.

* test_dictionary_prevalence_matches_matrix_columns -- this caught a real bug:
  prevalence was being counted over all annotated genomes while the matrix
  held only the QC-passing ones, so the dictionary overstated prevalence.

* test_matrix_zero_means_no_annotation_row -- a zero must mean "this symbol
  has no row for this genome", not "something went wrong upstream".

* test_declared_versions_match_installed_versions -- the pinned-version
  contract. If this fails, every annotation in the project is of unknown
  provenance.

Run (PowerShell, from the project root):
    .venv\\Scripts\\python.exe -m pytest tests\\test_amr_features.py -v
"""

from __future__ import annotations

import gzip
import importlib.util
import json
import hashlib
import json
import re
from pathlib import Path

import pandas as pd
import pytest
import yaml

PROJECT_ROOT = Path(__file__).resolve().parents[1]
CONFIG_PATH = PROJECT_ROOT / "configs" / "amrfinder.yaml"
GENOME_DIR = PROJECT_ROOT / "data" / "raw" / "genomes"
PILOT = PROJECT_ROOT / "data" / "metadata" / "pilot_manifest.tsv"
VERIFICATION = PROJECT_ROOT / "data" / "metadata" / "accession_verification.csv"


def load_module(filename: str):
    """Import a script whose name starts with a digit."""
    path = PROJECT_ROOT / "scripts" / filename
    spec = importlib.util.spec_from_file_location(path.stem.replace("-", "_"), path)
    assert spec and spec.loader
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


# --------------------------------------------------------------------------
# Fixtures
# --------------------------------------------------------------------------
@pytest.fixture(scope="module")
def cfg() -> dict:
    with CONFIG_PATH.open(encoding="utf-8") as handle:
        return yaml.safe_load(handle)


@pytest.fixture(scope="module")
def lock(cfg) -> dict:
    path = PROJECT_ROOT / cfg["outputs"]["version_lock"]
    if not path.exists():
        pytest.skip("no version lock; run scripts/06_setup_amrfinder.py")
    with path.open(encoding="utf-8") as handle:
        return json.load(handle)


@pytest.fixture(scope="module")
def pilot() -> pd.DataFrame:
    if not PILOT.exists():
        pytest.skip("no pilot manifest")
    return pd.read_csv(PILOT, sep="\t", dtype=str)


@pytest.fixture(scope="module")
def qc(cfg) -> pd.DataFrame:
    path = PROJECT_ROOT / cfg["outputs"]["qc_table"].format(manifest="pilot")
    if not path.exists():
        pytest.skip("no QC table; run scripts/08_assembly_qc.py")
    return pd.read_csv(path)


@pytest.fixture(scope="module")
def matrix(cfg) -> pd.DataFrame:
    path = PROJECT_ROOT / cfg["outputs"]["feature_matrix"].format(
        manifest="pilot")
    if not path.exists():
        pytest.skip("no feature matrix; run scripts/09_build_features.py")
    return pd.read_csv(path)


@pytest.fixture(scope="module")
def dictionary(cfg) -> pd.DataFrame:
    path = PROJECT_ROOT / cfg["outputs"]["feature_dictionary"]
    if not path.exists():
        pytest.skip("no feature dictionary")
    return pd.read_csv(path)


@pytest.fixture(scope="module")
def hits(cfg) -> pd.DataFrame:
    path = PROJECT_ROOT / cfg["outputs"]["features_long"].format(
        manifest="pilot")
    if not path.exists():
        pytest.skip("no long hits table")
    return pd.read_csv(path)


# --------------------------------------------------------------------------
# The WSL bridge: path translation
# --------------------------------------------------------------------------
def test_windows_paths_translate_to_wsl_mount_points():
    bridge = load_module("wsl_bridge.py")
    assert bridge.to_wsl_path(r"C:\Material\Repo\AMR-TRACE\configs\x.yaml") == (
        "/mnt/c/Material/Repo/AMR-TRACE/configs/x.yaml"
    )
    assert bridge.to_wsl_path(r"D:\data\genome.fna.gz") == "/mnt/d/data/genome.fna.gz"
    # Already-POSIX paths pass through, so a path can be translated twice.
    assert bridge.to_wsl_path("/mnt/c/already") == "/mnt/c/already"


def test_relative_paths_are_rejected_not_guessed():
    """A relative path resolved against the wrong directory is the failure
    mode this module exists to prevent: the script reads an empty directory
    and reports success on zero genomes."""
    bridge = load_module("wsl_bridge.py")
    for bad in ("data/raw/genomes", "genome.fna.gz", ""):
        with pytest.raises(ValueError):
            bridge.to_wsl_path(bad)


# --------------------------------------------------------------------------
# The pinned-version contract
# --------------------------------------------------------------------------
def test_declared_versions_match_installed_versions(cfg, lock):
    assert lock["amrfinder"]["version"] == str(cfg["tool"]["version"])
    assert lock["database"]["version"] == str(cfg["tool"]["database_version"])
    assert lock["database"]["major"] == str(cfg["tool"]["database_major"])


def test_installation_smoke_test_found_amr_genes(lock):
    smoke = lock.get("smoke_test", {})
    assert smoke.get("reference_cds_in", 0) > 0
    assert smoke.get("hits_on_amr_cds_subset", 0) > 0, (
        "the installation found no AMR genes in curated AMR reference CDS"
    )


def test_version_verification_rejects_a_mismatch(cfg, tmp_path):
    """The check must have teeth: a lock file claiming the wrong version has
    to be refused, or the pinning is decorative."""
    setup = load_module("06_setup_amrfinder.py")
    bad = {
        "amrfinder": {"version": "9.9.9"},
        "database": {"version": "1999-01-01.1", "major": "0.1"},
        "smoke_test": {"hits_on_amr_cds_subset": 0},
    }
    path = tmp_path / "bad.lock.json"
    path.write_text(json.dumps(bad), encoding="utf-8")
    problems = setup.verify_lock(cfg, path)
    assert len(problems) >= 3
    assert any("AMRFinderPlus version" in p for p in problems)
    assert any("database version" in p for p in problems)
    assert any("smoke test" in p for p in problems)


def test_a_missing_lock_file_is_a_problem_not_a_pass(cfg, tmp_path):
    setup = load_module("06_setup_amrfinder.py")
    problems = setup.verify_lock(cfg, tmp_path / "absent.json")
    assert problems, "an absent lock file must not verify successfully"


def test_installer_is_pinned_by_version_and_checksum(cfg):
    """An install step that fetches 'latest' is not pinned, and a milestone
    built on it is not reproducible. The URL must name an exact release and
    the expected digest must be recorded."""
    installer = cfg["tool"]["installer"]
    assert installer["url"].startswith("https://")
    assert "/latest/" not in installer["url"], "the installer URL must name an exact release"
    assert str(installer["version"]) in installer["url"]
    assert re.fullmatch(r"[0-9a-f]{64}", str(installer["sha256"])), "sha256 must be 64 hex chars"


def test_lock_file_records_that_the_installer_was_verified(lock, cfg):
    recorded = lock.get("installer", {})
    assert recorded.get("micromamba_sha256") == str(cfg["tool"]["installer"]["sha256"])
    assert recorded.get("micromamba_sha256_verified_before_execution") is True
    assert "/latest/" not in str(recorded.get("micromamba_source", ""))


def test_lock_file_is_valid_json_with_the_expected_shape(lock):
    """The lock file is written by a shell script. It used to be produced by
    an unquoted heredoc that pasted tool output into Python source, where a
    quote or backslash in a version string could have produced a syntactically
    valid file with wrong contents. Check the shape explicitly."""
    for section in ("platform", "amrfinder", "database", "dependencies", "installer", "smoke_test"):
        assert section in lock, section
    assert isinstance(lock["dependencies"]["packages"], list)
    assert lock["dependencies"]["packages"], "no package inventory was recorded"
    for package in lock["dependencies"]["packages"]:
        assert {"name", "version", "build"} <= set(package)
    # Values that came from other programs' output must have survived intact.
    assert lock["dependencies"]["blast"].startswith("blastp")
    assert "HMMER" in lock["dependencies"]["hmmer"]


# --------------------------------------------------------------------------
# Accession safety
# --------------------------------------------------------------------------
def test_unsafe_accessions_are_rejected():
    """Accessions become output filenames and originate in the AMR Portal's
    assembly_ID column, read over the network. A value containing a path
    separator would write outside the output directory."""
    runner = load_module("07_run_amrfinder.py")
    unsafe = [
        "../../etc/passwd",
        "a/b",
        "..",
        ".",
        "with space",
        "",
        "GCA_001.1; rm -rf /",
        "-starts-with-dash",
        "x" * 100,
        "tab\there",
        "newline\nhere",
    ]
    flagged = runner.validate_accessions(unsafe)
    assert set(flagged) == set(unsafe), (
        f"these unsafe accessions were not flagged: {set(unsafe) - set(flagged)}"
    )


def test_real_accessions_are_accepted(pilot):
    """The validation must not be so strict that it rejects the cohort."""
    runner = load_module("07_run_amrfinder.py")
    assert runner.validate_accessions(pilot["assembly_id"].tolist()) == []
    assert runner.validate_accessions(
        ["GCA_001284865.1", "GCF_000005845.2", "GCA_049354845.1"]
    ) == []


# --------------------------------------------------------------------------
# Assembly QC measurement
# --------------------------------------------------------------------------
def test_fast_fasta_parser_agrees_with_biopython(pilot):
    """scripts/08 counts bases at byte level for speed. Check it against
    Biopython, which is a completely separate implementation."""
    from Bio import SeqIO

    qc_module = load_module("08_assembly_qc.py")
    sample = pilot["assembly_id"].head(5).tolist()
    checked = 0

    for accession in sample:
        path = GENOME_DIR / f"{accession}.fna.gz"
        if not path.exists():
            continue
        checked += 1
        ours = qc_module.measure_genome(path)

        with gzip.open(path, "rt") as handle:
            records = list(SeqIO.parse(handle, "fasta"))
        sequences = [str(record.seq).upper() for record in records]

        assert ours["n_records"] == len(records), accession
        assert ours["total_length"] == sum(len(s) for s in sequences), accession

        acgt = sum(s.count(b) for s in sequences for b in "ACGT")
        gc = sum(s.count(b) for s in sequences for b in "GC")
        assert ours["gc_percent"] == pytest.approx(100.0 * gc / acgt, abs=1e-4), accession

        ambiguous = sum(len(s) for s in sequences) - acgt
        assert ours["n_ambiguous"] == ambiguous, accession

    if checked == 0:
        pytest.skip("no pilot genomes on disk")


def test_n50_is_computed_correctly():
    """N50 by definition, on inputs where the answer is known by hand."""
    qc_module = load_module("08_assembly_qc.py")
    # Total 100; descending 50, 30, 20. Cumulative 50 reaches 50% at 50.
    assert qc_module.n_statistic([50, 30, 20], 50) == 50
    # 90% of 100 is 90; 50+30=80 < 90, +20=100 >= 90 -> 20.
    assert qc_module.n_statistic([50, 30, 20], 90) == 20
    assert qc_module.n_statistic([10], 50) == 10
    assert qc_module.n_statistic([], 50) == 0


def test_measured_assembly_stats_match_ncbi_exactly(qc):
    """Length, contig count and contig N50 must agree with NCBI exactly.

    Contig count agreeing is the meaningful part: it proves that splitting
    FASTA records at runs of >= 10 N reproduces NCBI's own contig
    boundaries, which is the records-versus-contigs distinction that caused
    a false quarantine in M2.
    """
    comparable = qc.dropna(subset=["total_sequence_length", "number_of_contigs", "contig_n50"])
    assert len(comparable) > 0
    assert (comparable["total_length"] == comparable["total_sequence_length"]).all()
    assert (comparable["n_contigs_measured"] == comparable["number_of_contigs"]).all()
    assert (comparable["contig_n50_measured"] == comparable["contig_n50"]).all()


def test_measured_gc_agrees_with_ncbi_on_its_published_grid(qc):
    """NCBI publishes GC% quantised to 0.5 pp, so the comparison is made on
    that grid. Comparing raw values would always fail and tell us nothing."""
    quantum = 0.5
    comparable = qc.dropna(subset=["gc_percent_ncbi"])
    assert len(comparable) > 0
    on_grid = (comparable["gc_percent"] / quantum).round() * quantum
    assert (on_grid == comparable["gc_percent_ncbi"]).all()


def test_qc_thresholds_are_applied_as_declared(qc, cfg):
    thresholds = cfg["qc"]
    for _, row in qc.iterrows():
        expected_pass = (
            thresholds["min_total_length"] <= row["total_length"] <= thresholds["max_total_length"]
            and row["n_contigs_measured"] <= thresholds["max_contigs"]
            and row["contig_n50_measured"] >= thresholds["min_contig_n50"]
            and thresholds["min_gc_percent"] <= row["gc_percent"] <= thresholds["max_gc_percent"]
            and row["ambiguous_fraction"] <= thresholds["max_ambiguous_fraction"]
        )
        assert bool(row["qc_pass"]) == expected_pass, row["assembly_id"]


def test_qc_failures_record_a_reason(qc):
    failures = qc[~qc["qc_pass"].astype(bool)]
    for _, row in failures.iterrows():
        assert isinstance(row["qc_fail_reasons"], str) and row["qc_fail_reasons"].strip()
    passes = qc[qc["qc_pass"].astype(bool)]
    assert passes["qc_fail_reasons"].fillna("").eq("").all()


# --------------------------------------------------------------------------
# The annotation run
# --------------------------------------------------------------------------
def test_every_pilot_genome_produced_an_annotation(cfg, pilot):
    raw_dir = PROJECT_ROOT / cfg["outputs"]["annotations_dir"]
    if not raw_dir.exists():
        pytest.skip("no annotations; run scripts/07_run_amrfinder.py")
    missing = [
        accession
        for accession in pilot["assembly_id"]
        if not (raw_dir / f"{accession}.tsv").exists()
    ]
    assert not missing, f"no annotation output for {missing[:5]}"


def test_annotations_are_kept_apart_from_the_runs_control_files(cfg):
    """Per-genome outputs and the run's control files must not share a
    directory. When they did, an accession named "run_ledger" would have
    written run_ledger.tsv over the ledger. Separating them removes the
    collision class instead of maintaining a list of reserved names."""
    control_dir = PROJECT_ROOT / cfg["outputs"]["raw_dir"]
    annotations_dir = PROJECT_ROOT / cfg["outputs"]["annotations_dir"]
    if not annotations_dir.exists():
        pytest.skip("no annotations")

    assert annotations_dir != control_dir
    assert control_dir in annotations_dir.parents or annotations_dir.is_relative_to(control_dir)

    # Nothing in the annotations directory may be anything but a per-genome file.
    strays = [
        path.name
        for path in annotations_dir.iterdir()
        if not (path.is_file() and path.suffix == ".tsv"
                and re.fullmatch(r"GC[AF]_[0-9]{9}\.[0-9]+", path.stem))
    ]
    assert not strays, f"non-genome entries in the annotations directory: {strays}"

    # And no per-genome file may be left beside the control files.
    leftovers = [
        path.name
        for path in control_dir.iterdir()
        if path.is_file() and re.fullmatch(r"GC[AF]_[0-9]{9}\.[0-9]+", path.stem)
    ]
    assert not leftovers, f"per-genome output still beside control files: {leftovers}"


def test_an_accession_cannot_collide_with_a_control_filename():
    """Even with the directories separated, the accession pattern should not
    admit a value that looks like one of the run's control files."""
    runner = load_module("07_run_amrfinder.py")
    control_names = [
        "run_ledger",
        "run_parameters",
        "genome_list_pilot",
        "genome_list_full",
        "logs",
    ]
    assert set(runner.validate_accessions(control_names)) == set(control_names)


def test_run_ledger_reports_every_genome_as_ok(cfg, pilot):
    ledger_path = PROJECT_ROOT / cfg["outputs"]["raw_dir"] / "run_ledger.tsv"
    if not ledger_path.exists():
        pytest.skip("no run ledger")
    ledger = pd.read_csv(ledger_path, sep="\t", dtype=str).drop_duplicates(
        subset="assembly_id", keep="last"
    )
    assert set(pilot["assembly_id"]) <= set(ledger["assembly_id"])
    not_ok = ledger[ledger["status"] != "ok"]
    assert not_ok.empty, f"non-ok statuses: {not_ok['status'].tolist()[:5]}"


def test_annotation_output_has_the_columns_the_parser_expects(cfg, pilot):
    """A silent AMRFinderPlus output-format change would otherwise surface as
    a feature matrix with missing columns rather than as an error."""
    builder = load_module("09_build_features.py")
    raw_dir = PROJECT_ROOT / cfg["outputs"]["annotations_dir"]
    path = raw_dir / f"{pilot['assembly_id'].iloc[0]}.tsv"
    if not path.exists():
        pytest.skip("no annotations")
    header = pd.read_csv(path, sep="\t", nrows=0).columns
    missing = [c for c in builder.KEEP_COLUMNS if c not in header]
    assert not missing, f"AMRFinderPlus output is missing {missing}"


def test_empty_annotation_is_distinguished_from_a_failed_one(cfg, tmp_path):
    """A genome with no AMR genes and a genome whose run crashed must not end
    up looking the same. The first is a result; the second is missing data."""
    builder = load_module("09_build_features.py")
    raw_dir = PROJECT_ROOT / cfg["outputs"]["annotations_dir"]
    real = next(raw_dir.glob("GCA_*.tsv"), None)
    if real is None:
        pytest.skip("no annotations")

    # Header only: a real "nothing found" result.
    header = pd.read_csv(real, sep="\t", nrows=0)
    header.to_csv(tmp_path / "EMPTY.tsv", sep="\t", index=False)
    long = builder.read_annotations(tmp_path, ["EMPTY"])
    assert long.empty
    assert long.attrs["genomes_with_no_elements"] == ["EMPTY"]

    # No file at all: must raise, not return an empty frame.
    with pytest.raises(SystemExit):
        builder.read_annotations(tmp_path, ["NOT_RUN"])


# --------------------------------------------------------------------------
# The feature matrix
# --------------------------------------------------------------------------
def test_matrix_contains_exactly_the_qc_passing_genomes(matrix, qc, cfg):
    if not cfg["qc"]["exclude_failures"]:
        pytest.skip("QC gate not enforced")
    expected = set(qc[qc["qc_pass"].astype(bool)]["assembly_id"])
    assert set(matrix["assembly_id"]) == expected


def test_feature_blocks_are_binary_and_complete(matrix):
    blocks = [c for c in matrix.columns if c.startswith(("A_gene_", "B_point_"))]
    assert blocks, "no block A or B features"
    subset = matrix[blocks]
    assert not subset.isna().any().any(), "a presence/absence feature cannot be missing"
    assert set(pd.unique(subset.to_numpy().ravel())) <= {0, 1}


def test_blocks_are_labelled_and_disjoint(matrix):
    """The brief requires three separately identifiable blocks, so prefixes
    have to partition the feature columns unambiguously."""
    prefixes = ("A_gene_", "B_point_", "C_qc_", "M_")
    reserved = {"assembly_id", "biosample_id", "phenotype"}
    for column in matrix.columns:
        if column in reserved:
            continue
        matches = [p for p in prefixes if column.startswith(p)]
        assert len(matches) == 1, f"{column!r} does not belong to exactly one block"


def test_metadata_is_present_but_clearly_not_a_feature(matrix):
    """Source database correlates with both lineage and label, so it must be
    carried for stratification and never be mistaken for a feature."""
    assert "M_source_database" in matrix.columns
    assert "phenotype" in matrix.columns
    assert not any(c.startswith(("A_", "B_", "C_")) for c in ["M_source_database"])


def test_rare_feature_cutoff_is_honoured(matrix, cfg):
    minimum = int(cfg["features"]["min_isolate_count"])
    for column in [c for c in matrix.columns if c.startswith(("A_gene_", "B_point_"))]:
        assert int(matrix[column].sum()) >= minimum, column


def test_dictionary_prevalence_matches_matrix_columns(matrix, dictionary):
    """Caught a real bug: prevalence was counted over all annotated genomes
    while the matrix held only the QC-passing subset, so the dictionary
    overstated how common every gene was."""
    included = dictionary[dictionary["included"] == True]  # noqa: E712
    checked = 0
    for _, row in included.iterrows():
        column = row["column"]
        if column not in matrix.columns or pd.isna(row.get("n_isolates")):
            continue
        checked += 1
        assert int(row["n_isolates"]) == int(matrix[column].sum()), column
        assert float(row["prevalence"]) == pytest.approx(
            matrix[column].sum() / len(matrix), abs=1e-6
        ), column
    assert checked > 0, "no dictionary entries were actually compared"


def test_every_matrix_column_is_documented(matrix, dictionary):
    documented = set(dictionary["column"])
    undocumented = [c for c in matrix.columns if c not in documented]
    assert not undocumented, f"columns absent from the dictionary: {undocumented[:10]}"


def test_matrix_zero_means_no_annotation_row(matrix, hits):
    """A zero must trace back to the absence of a hit row for that symbol in
    that genome, not to a join or reindex that quietly dropped data."""
    amr = hits[hits["element_type"] == "AMR"]
    present: dict[str, set[str]] = {
        accession: set(group["element_symbol"].dropna())
        for accession, group in amr.groupby("assembly_id")
    }
    indexed = matrix.set_index("assembly_id")
    columns = [c for c in indexed.columns if c.startswith(("A_gene_", "B_point_"))]
    mismatches = []
    for accession, row in indexed.iterrows():
        called = present.get(accession, set())
        for column in columns:
            symbol = column.removeprefix("A_gene_").removeprefix("B_point_")
            if bool(row[column]) != (symbol in called):
                mismatches.append((accession, column))
    assert not mismatches, f"matrix disagrees with the long table: {mismatches[:5]}"


def test_point_mutations_and_acquired_genes_are_not_mixed(matrix, hits):
    """Block A and block B exist as separate blocks because acquired genes and
    chromosomal point mutations are different kinds of evidence. A symbol in
    the wrong block would make that distinction meaningless."""
    amr = hits[hits["element_type"] == "AMR"]
    subtype_of = (
        amr.groupby("element_symbol")["element_subtype"].agg(lambda s: set(s)).to_dict()
    )
    for column in matrix.columns:
        if column.startswith("A_gene_"):
            symbol, expected = column.removeprefix("A_gene_"), "AMR"
        elif column.startswith("B_point_"):
            symbol, expected = column.removeprefix("B_point_"), "POINT"
        else:
            continue
        if symbol in subtype_of:
            assert expected in subtype_of[symbol], f"{column} has subtype {subtype_of[symbol]}"


def test_stress_and_virulence_elements_are_not_features(matrix, hits):
    """--plus was used, so stress and virulence elements were detected. They
    are kept in the long table for auditability and must not reach the
    matrix."""
    non_amr = set(
        hits[hits["element_type"].isin(["STRESS", "VIRULENCE"])]["element_symbol"].dropna()
    )
    amr = set(hits[hits["element_type"] == "AMR"]["element_symbol"].dropna())
    # Only symbols that are exclusively non-AMR should be absent.
    exclusively_non_amr = non_amr - amr
    assert exclusively_non_amr, "no stress/virulence elements found; was --plus used?"
    leaked = [
        c
        for c in matrix.columns
        if c.startswith(("A_gene_", "B_point_"))
        and c.removeprefix("A_gene_").removeprefix("B_point_") in exclusively_non_amr
    ]
    assert not leaked, f"non-AMR elements leaked into the feature blocks: {leaked}"


def test_target_gene_features_exist(matrix, cfg):
    """The project is about tetracycline. If no tetracycline determinant
    survived into the matrix, something upstream is wrong regardless of what
    else passes."""
    tet = [c for c in matrix.columns if c.startswith("A_gene_tet(")]
    assert tet, "no tetracycline genes in the feature matrix"


# --------------------------------------------------------------------------
# The portal comparison
# --------------------------------------------------------------------------
@pytest.fixture(scope="module")
def comparison(cfg) -> pd.DataFrame:
    path = PROJECT_ROOT / cfg["outputs"]["portal_comparison"]
    if not path.exists():
        pytest.skip("no portal comparison; run scripts/10_compare_portal.py")
    return pd.read_csv(path)


def test_comparison_covers_every_assembly_for_both_subtypes(comparison, pilot):
    for subtype in ("AMR", "POINT"):
        subset = comparison[comparison["subtype"] == subtype]
        assert set(subset["assembly_id"]) == set(pilot["assembly_id"])


def test_comparison_set_arithmetic_is_consistent(comparison):
    """Internal consistency: the shared and exclusive counts must reconstruct
    each side's total, or the sets were built wrongly."""
    assert (comparison["n_shared"] + comparison["n_portal_only"] == comparison["n_portal"]).all()
    assert (comparison["n_shared"] + comparison["n_ours_only"] == comparison["n_ours"]).all()


def test_assemblies_absent_from_the_portal_are_still_annotated(comparison):
    """These isolates are the selection bias documented in assessment 3.2:
    the portal's merged table drops them. We annotate them ourselves, so they
    must have our calls even with no portal rows."""
    absent = comparison[
        (comparison["subtype"] == "AMR") & (~comparison["in_portal_table"])
    ]
    if absent.empty:
        pytest.skip("every assembly is present in the portal genotype table")
    assert (absent["n_portal"] == 0).all()
    assert absent["n_ours"].sum() > 0, (
        "assemblies missing from the portal produced no annotations of our own, "
        "which would defeat the purpose of annotating independently"
    )


# --------------------------------------------------------------------------
# M4: the rule-based baseline
# --------------------------------------------------------------------------
def test_wilson_interval_matches_an_independent_implementation():
    """Checked against scipy's own Wilson interval rather than against the
    same formula written twice, which would only prove it is self-consistent."""
    from scipy import stats

    baseline = load_module("11_rule_baseline.py")
    z = float(stats.norm.ppf(0.975))
    for successes, total in [(41, 42), (52, 53), (1, 10), (0, 7), (7, 7), (19, 20)]:
        mine = baseline.wilson(successes, total, z)
        theirs = stats.binomtest(successes, total).proportion_ci(
            method="wilson", confidence_level=0.95
        )
        assert mine[0] == pytest.approx(theirs.low, abs=1e-9)
        assert mine[1] == pytest.approx(theirs.high, abs=1e-9)


def test_wilson_does_not_claim_certainty_at_the_boundary():
    """Why Wilson rather than Wald: at k == n the Wald interval collapses to
    [1, 1] and asserts a certainty 42 isolates cannot support."""
    baseline = load_module("11_rule_baseline.py")
    low, high = baseline.wilson(42, 42, 1.96)
    assert high == 1.0
    assert low < 1.0, "an interval of zero width at the boundary is the bug Wilson avoids"
    assert low > 0.9, "but it should still be a tight interval for 42/42"


def test_confusion_matrix_partitions_the_isolates():
    baseline = load_module("11_rule_baseline.py")
    truth = pd.Series(["resistant"] * 6 + ["susceptible"] * 4)
    predicted = pd.Series(["resistant"] * 5 + ["susceptible"] * 3 + ["resistant"] * 2)
    result = baseline.evaluate(truth, predicted, 0.95, 42)
    assert result["tp"] + result["fn"] + result["tn"] + result["fp"] == len(truth)
    assert result["n"] == len(truth)
    assert result["discordant"] == result["fp"] + result["fn"]


def test_balanced_accuracy_is_the_mean_of_sensitivity_and_specificity():
    """Stated in the audit as the reason no separate AUROC is reported."""
    baseline = load_module("11_rule_baseline.py")
    truth = pd.Series(["resistant"] * 7 + ["susceptible"] * 9)
    predicted = pd.Series(["resistant"] * 6 + ["susceptible"] * 8 + ["resistant"] * 2)
    result = baseline.evaluate(truth, predicted, 0.95, 42)
    assert result["balanced_accuracy"] == pytest.approx(
        (result["sensitivity"] + result["specificity"]) / 2
    )


def test_bootstrap_interval_is_reproducible():
    baseline = load_module("11_rule_baseline.py")
    first = baseline.balanced_accuracy_interval(41, 1, 52, 1, 0.95, 42)
    again = baseline.balanced_accuracy_interval(41, 1, 52, 1, 0.95, 42)
    assert first == again, "the same seed must give the same interval"
    assert first[0] <= 0.9787 <= first[1]

    # Not asserted: that a different seed gives a different interval. At this
    # confusion matrix a resampled sensitivity can only be a multiple of 1/42,
    # so the 2.5th and 97.5th percentiles land on the same two values whatever
    # the seed. That is the estimator being coarse, not the seed being ignored.
    # What is worth asserting is that the interval responds to the data and
    # widens as the counts get smaller.
    wide = baseline.balanced_accuracy_interval(8, 2, 8, 2, 0.95, 42)
    assert (wide[1] - wide[0]) > (first[1] - first[0]), (
        "20 isolates should give a wider interval than 95"
    )


def test_rule_selects_genes_by_catalogue_subclass_not_a_hardcoded_list(cfg):
    """The rule must not contain a list of gene symbols. A determinant that is
    new to the catalogue has to be caught without editing the script."""
    baseline = load_module("11_rule_baseline.py")
    source = (PROJECT_ROOT / "scripts" / "11_rule_baseline.py").read_text(encoding="utf-8")
    for symbol in ["tet(A)", "tet(B)", "tet(M)"]:
        assert symbol not in source, f"{symbol} is hard-coded in the baseline script"

    hits = pd.DataFrame({
        "assembly_id": ["a", "b", "c", "d"],
        "element_type": ["AMR"] * 4,
        "element_subtype": ["AMR", "AMR", "POINT", "AMR"],
        "drug_subclass": ["TETRACYCLINE", "tetracycline", "TETRACYCLINE", "BETA-LACTAM"],
        "element_symbol": ["tet(X99)", "tet(A)", "marR_S3N", "blaTEM-1"],
        "method": ["EXACTX"] * 4,
    })
    selected = baseline.tetracycline_calls(hits, "TETRACYCLINE")
    assert set(selected["assembly_id"]) == {"a", "b"}, (
        "should take an unseen tet gene and be case-insensitive, while excluding "
        "point mutations and other drug classes"
    )


def test_baseline_counts_never_exceed_the_evaluated_population(cfg):
    """Regression test. The audit first reported 'acrF (97/95)' because gene
    prevalence was counted over all 100 annotated genomes while the evaluation
    ran on the 95 that passed QC."""
    audit_path = PROJECT_ROOT / cfg["outputs"]["baseline_audit"]
    if not audit_path.exists():
        pytest.skip("no baseline audit; run scripts/11_rule_baseline.py")
    text = audit_path.read_text(encoding="utf-8")
    fractions = re.findall(r"\((\d+)/(\d+)\)", text)
    assert fractions, "expected prevalence fractions in the audit"
    for numerator, denominator in fractions:
        assert int(numerator) <= int(denominator), (
            f"{numerator}/{denominator} is impossible: a count over a different "
            "population than the denominator"
        )


def test_baseline_outcome_labels_agree_with_the_predictions(cfg):
    path = PROJECT_ROOT / cfg["outputs"]["baseline_predictions"]
    if not path.exists():
        pytest.skip("no baseline predictions")
    table = pd.read_csv(path)
    expected = [
        "TP" if t == "resistant" and p == "resistant"
        else "FN" if t == "resistant"
        else "FP" if p == "resistant"
        else "TN"
        for t, p in zip(table["phenotype"], table["predicted"])
    ]
    assert list(table["outcome"]) == expected


def test_a_predicted_resistant_isolate_carries_a_determinant(cfg):
    """The rule's one claim: it predicts resistant exactly when it found a
    tetracycline determinant. A predicted-resistant isolate with an empty gene
    column would mean the prediction came from somewhere else."""
    path = PROJECT_ROOT / cfg["outputs"]["baseline_predictions"]
    if not path.exists():
        pytest.skip("no baseline predictions")
    table = pd.read_csv(path).fillna({"tet_genes": ""})
    says_resistant = table["predicted"] == "resistant"
    assert (table.loc[says_resistant, "tet_genes"] != "").all()
    assert (table.loc[~says_resistant, "tet_genes"] == "").all()


def test_discordant_file_is_exactly_the_misclassified_isolates(cfg):
    predictions_path = PROJECT_ROOT / cfg["outputs"]["baseline_predictions"]
    discordant_path = PROJECT_ROOT / cfg["outputs"]["baseline_discordant"]
    if not predictions_path.exists() or not discordant_path.exists():
        pytest.skip("no baseline outputs")
    predictions = pd.read_csv(predictions_path)
    discordant = pd.read_csv(discordant_path)
    expected = set(
        predictions[predictions["outcome"].isin(["FP", "FN"])]["assembly_id"]
    )
    assert set(discordant["assembly_id"]) == expected


def test_the_baseline_rule_is_pre_specified_in_config(cfg):
    """The rule has to live in the config, not in the script, so that the
    commit that fixed it precedes the commit that evaluated it."""
    spec = cfg["baseline"]
    assert spec["primary"]["subclass"] == cfg["features"]["tetracycline_subclass"], (
        "the baseline's subclass must be the one M3 fixed, not a second copy "
        "that could drift from it"
    )
    assert spec["primary"]["feature_block"] == "A"
    assert {v["name"] for v in spec["variants"]} >= {
        "exclude_partial_calls", "include_marR_S3N", "portal_features"
    }
    assert 0 < spec["confidence_level"] < 1
    for variant in spec["variants"]:
        assert variant.get("description", "").strip(), (
            f"variant {variant['name']} has no pre-specified rationale"
        )


def test_baseline_agrees_with_the_feature_matrix_route(cfg, pilot):
    """The rule reads the long table; an M7 model will read the matrix. If the
    rare-feature filter removed a tetracycline gene the two would disagree and
    the baseline would be scored against features the model cannot see."""
    matrix_path = PROJECT_ROOT / cfg["outputs"]["feature_matrix"].format(
        manifest="pilot")
    predictions_path = PROJECT_ROOT / cfg["outputs"]["baseline_predictions"]
    if not matrix_path.exists() or not predictions_path.exists():
        pytest.skip("no baseline outputs")
    matrix = pd.read_csv(matrix_path).set_index("assembly_id")
    predictions = pd.read_csv(predictions_path).set_index("assembly_id")
    tet_columns = [
        c for c in matrix.columns
        if c.startswith("A_gene_tet(")
    ]
    assert tet_columns, "no tetracycline columns in the matrix at all"
    from_matrix = matrix[tet_columns].max(axis=1).astype(bool)
    from_rule = predictions["predicted"].reindex(from_matrix.index) == "resistant"
    assert from_matrix.equals(from_rule.rename(None)), (
        "the long-table rule and the matrix disagree: check whether the "
        "rare-feature filter dropped a tetracycline gene"
    )


# --------------------------------------------------------------------------
# The portal cache: data that crossed a network boundary and sat on disk
# --------------------------------------------------------------------------
def _write_cache(directory, release="2026-07", manifest="pilot", columns=None, body=None):
    csv_path = directory / "portal.csv"
    json_path = directory / "portal.provenance.json"
    csv_path.write_text(
        body if body is not None
        else "assembly_id,element_symbol,element_type,element_subtype,drug_subclass\n"
             "GCA_000000001.1,tet(A),AMR,AMR,TETRACYCLINE\n",
        encoding="utf-8",
    )
    json_path.write_text(json.dumps({
        "release": release,
        "manifest": manifest,
        "columns": columns if columns is not None else [
            "assembly_id", "element_symbol", "element_type",
            "element_subtype", "drug_subclass",
        ],
        "sha256": hashlib.sha256(csv_path.read_bytes()).hexdigest(),
    }), encoding="utf-8")
    return csv_path, json_path


def test_a_valid_portal_cache_is_accepted(tmp_path):
    baseline = load_module("11_rule_baseline.py")
    csv_path, json_path = _write_cache(tmp_path)
    cohort_cfg = {"source": {"release": "2026-07"}}
    assert baseline.verify_portal_cache(csv_path, json_path, cohort_cfg, "pilot") == []


@pytest.mark.parametrize(
    "kwargs, manifest, expected",
    [
        ({"release": "2019-01"}, "pilot", "release mismatch"),
        ({"manifest": "full"}, "pilot", "manifest mismatch"),
        ({"columns": ["assembly_id"]}, "pilot", "missing column"),
    ],
)
def test_an_untrustworthy_portal_cache_is_refused(tmp_path, kwargs, manifest, expected):
    """The cache holds data that came over the network. M3's pattern is to
    declare a version, observe what is present and refuse on a mismatch; the
    same gate applies here, because a cache from an earlier portal release
    would be compared against current annotations and the difference blamed on
    annotation quality -- the very thing the comparison measures."""
    baseline = load_module("11_rule_baseline.py")
    csv_path, json_path = _write_cache(tmp_path, **kwargs)
    cohort_cfg = {"source": {"release": "2026-07"}}
    problems = baseline.verify_portal_cache(csv_path, json_path, cohort_cfg, manifest)
    assert problems, f"expected a refusal mentioning {expected!r}"
    assert any(expected in problem for problem in problems), problems


def test_a_tampered_portal_cache_is_refused(tmp_path):
    baseline = load_module("11_rule_baseline.py")
    csv_path, json_path = _write_cache(tmp_path)
    with csv_path.open("a", encoding="utf-8") as handle:
        handle.write("GCA_000000002.1,tet(B),AMR,AMR,TETRACYCLINE\n")
    problems = baseline.verify_portal_cache(
        csv_path, json_path, {"source": {"release": "2026-07"}}, "pilot"
    )
    assert any("has changed since it was written" in p for p in problems), problems


def test_a_portal_cache_without_provenance_is_refused(tmp_path):
    baseline = load_module("11_rule_baseline.py")
    csv_path, json_path = _write_cache(tmp_path)
    json_path.unlink()
    problems = baseline.verify_portal_cache(
        csv_path, json_path, {"source": {"release": "2026-07"}}, "pilot"
    )
    assert problems and "does not exist" in problems[0]


def test_portal_values_are_validated_not_escaped():
    """Hyphen and plus are legitimate inside a determinant name (blaTEM-1,
    BETA-LACTAM); leading = + - @ or a control character is the spreadsheet
    formula vector. Escaping instead of refusing would rewrite "=tet(A)" into
    a different gene symbol, trading a spreadsheet bug for a data one."""
    comparer = load_module("10_compare_portal.py")
    pattern = comparer.SAFE_PORTAL_VALUE
    for value in ["tet(A)", "blaTEM-1", "aac(6')-Ib", "BETA-LACTAM",
                  "23S_rRNA", "LINCOSAMIDE/MACROLIDE", "GCA_001284865.1", ""]:
        assert pattern.fullmatch(value), f"rejected a real catalogue value: {value!r}"
    for value in ["=cmd()", "+1", "-2+3", "@SUM(A1)", "tet\tA", "a\nb", "\rX"]:
        assert not pattern.fullmatch(value), f"accepted a hostile value: {value!r}"


def test_the_local_portal_cache_verifies(cfg):
    """The working cache must satisfy its own gate.

    Not "committed": data/interim/ is gitignored, so the cache and its sidecar
    exist only on the machine that ran script 10. That is the right place for
    them -- they are regenerable network data, not source -- but it means this
    check is of the local working copy and skips on a fresh clone.
    """
    baseline = load_module("11_rule_baseline.py")
    csv_path = PROJECT_ROOT / cfg["outputs"]["portal_genotype"].format(manifest="pilot")
    json_path = PROJECT_ROOT / cfg["outputs"]["portal_provenance"].format(manifest="pilot")
    if not csv_path.exists():
        pytest.skip("no portal cache; run scripts/10_compare_portal.py")
    with (PROJECT_ROOT / "configs" / "cohort.yaml").open(encoding="utf-8") as handle:
        cohort_cfg = yaml.safe_load(handle)
    assert baseline.verify_portal_cache(csv_path, json_path, cohort_cfg, "pilot") == []


def test_the_portal_cache_path_is_manifest_qualified(cfg):
    """Script 10 accepts --manifest full, which would otherwise overwrite the
    pilot's cache with 8,172 assemblies' rows under a name saying 'pilot'."""
    for key in ("portal_genotype", "portal_provenance"):
        assert "{manifest}" in cfg["outputs"][key], key
    assert cfg["outputs"]["portal_genotype"].format(
        manifest="pilot"
    ) != cfg["outputs"]["portal_genotype"].format(manifest="full")
