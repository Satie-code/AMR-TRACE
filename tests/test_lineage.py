"""
AMR-TRACE | M5 lineage assignment tests

Guards the properties the method selection rests on, so a later change that
breaks one is caught rather than quietly changing what "lineage" means.
"""

from __future__ import annotations

import importlib.util
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
import yaml

PROJECT_ROOT = Path(__file__).resolve().parents[1]
SCRIPTS = PROJECT_ROOT / "scripts"


def load_module(filename: str):
    """Import a digit-prefixed script, which a plain import statement cannot."""
    path = SCRIPTS / filename
    name = "m5_" + filename.replace(".py", "").replace("-", "_")
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


@pytest.fixture(scope="module")
def cfg():
    with (PROJECT_ROOT / "configs" / "lineage.yaml").open(encoding="utf-8") as handle:
        return yaml.safe_load(handle)


@pytest.fixture(scope="module")
def assignments(cfg):
    path = PROJECT_ROOT / cfg["outputs"]["assignments"].format(manifest="pilot")
    if not path.exists():
        pytest.skip("no lineage assignments; run scripts 12-14")
    return pd.read_csv(path)


# --------------------------------------------------------------------------
# The pre-specification
# --------------------------------------------------------------------------
def test_every_criterion_is_declared_with_a_reason(cfg):
    """The criteria are the pre-specification. Each needs a stated question so
    the audit cannot quietly reinterpret one after seeing a result."""
    criteria = cfg["criteria"]
    registered = cfg["gate"]["pilot_must_pass"]
    assert set(registered) <= set(criteria)
    for name in registered:
        assert criteria[name].get("question", "").strip(), f"{name} has no question"

    # Anything in the criteria block that is NOT registered must say so, so it
    # cannot be mistaken for part of the pre-specification.
    for name, body in criteria.items():
        if name in registered:
            continue
        assert body.get("status", "").startswith("supplementary"), (
            f"{name} is not registered but does not declare a supplementary status"
        )
        assert body.get("governs_gate") is False, f"{name} must not govern the gate"


def test_the_gate_blocks_full_cohort_processing(cfg):
    assert cfg["gate"]["full_cohort_blocked_until_recorded"] is True
    assert len(cfg["gate"]["pilot_must_pass"]) == 6


def test_poppunk_version_constraints_are_pinned(cfg):
    """Both were found by failure, not foresight. If someone drops them the
    environment silently stops working, so they are asserted here too."""
    constraints = cfg["tool"]["constraints"]
    assert constraints["setuptools"] == "<81"
    assert constraints["graph-tool"] == "<3"


def test_the_lock_records_what_was_installed(cfg):
    lock_path = PROJECT_ROOT / cfg["outputs"]["version_lock"]
    if not lock_path.exists():
        pytest.skip("no lineage lock; run scripts/12_setup_lineage.py")
    lock = json.loads(lock_path.read_text(encoding="utf-8"))
    assert lock["declared_versions_verified_against_installed"] is True
    for name, declared in cfg["tool"]["packages"].items():
        assert lock["tools"][name]["observed"] == declared
    # The constraints must be recorded with what was actually resolved, not
    # merely with the requirement.
    for name in cfg["tool"]["constraints"]:
        assert lock["constraints"][name]["observed"], f"{name} has no observed version"


def test_the_achtman_mlst_scheme_is_required_not_the_pasteur_one():
    """The schemes are called 'ecoli' (Pasteur) and 'ecoli_achtman_4'
    (Achtman). The obvious-looking name is the wrong one: it typed 66 of 100
    pilot genomes under labels the literature does not use, against 99 of 100
    and ST131/ST167/ST1193 for Achtman."""
    setup = (SCRIPTS / "wsl" / "12_setup_lineage.sh").read_text(encoding="utf-8")
    assert "ecoli_achtman_4" in setup
    evaluate = (SCRIPTS / "13_lineage_evaluate.py").read_text(encoding="utf-8")
    assert 'default="ecoli_achtman_4"' in evaluate


# --------------------------------------------------------------------------
# Clustering behaviour
# --------------------------------------------------------------------------
def _condensed(points: np.ndarray) -> np.ndarray:
    from scipy.spatial.distance import squareform
    matrix = np.abs(points[:, None, :] - points[None, :, :]).sum(axis=2)
    np.fill_diagonal(matrix, 0.0)
    return squareform(matrix, checks=False)


def test_clustering_is_deterministic():
    clusterer = load_module("14_lineage_cluster.py")
    condensed = _condensed(np.random.default_rng(0).random((40, 3)))
    first = clusterer.cluster_at(condensed, "average", 0.5)
    again = clusterer.cluster_at(condensed, "average", 0.5)
    assert np.array_equal(first, again)


def test_a_finer_threshold_never_gives_fewer_clusters():
    """Monotonicity. A sweep that violated this would mean the clustering is
    not a hierarchy cut and the sensitivity table could not be read as one."""
    clusterer = load_module("14_lineage_cluster.py")
    condensed = _condensed(np.random.default_rng(1).random((50, 2)))
    counts = [
        len(set(clusterer.cluster_at(condensed, "average", t)))
        for t in (0.05, 0.1, 0.2, 0.4, 0.8)
    ]
    assert counts == sorted(counts, reverse=True), counts


# --------------------------------------------------------------------------
# The triangle encoding
# --------------------------------------------------------------------------
def test_triangle_round_trips_through_scipys_condensed_form(tmp_path):
    """mash writes a LOWER triangle; scipy's condensed form is indexed by
    (min, max). The index arithmetic between them is the one place a silent
    transposition could mispair every distance."""
    import sys as _sys
    _sys.path.insert(0, str(SCRIPTS))
    from lineage_io import read_triangle
    from scipy.spatial.distance import squareform

    rng = np.random.default_rng(3)
    points = rng.random((12, 2))
    square = np.abs(points[:, None, :] - points[None, :, :]).sum(axis=2)
    np.fill_diagonal(square, 0.0)

    names = [f"GCA_{i:09d}.1" for i in range(12)]
    lines = ["\t12"]
    for i, name in enumerate(names):
        cells = "\t".join(f"{square[i, j]:.6f}" for j in range(i))
        lines.append(f"/path/{name}.fna.gz" + ("\t" + cells if cells else ""))
    path = tmp_path / "tri.txt"
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")

    read_names, condensed = read_triangle(path)
    assert read_names == names
    assert np.allclose(condensed, squareform(np.round(square, 6), checks=False))


def test_a_truncated_triangle_is_refused(tmp_path):
    """A short distance file would silently change every cluster, so it must
    fail rather than be padded with zeros -- which would read as 'identical'."""
    import sys as _sys
    _sys.path.insert(0, str(SCRIPTS))
    from lineage_io import read_triangle

    path = tmp_path / "short.txt"
    path.write_text("\t4\na\nb\t0.1\nc\t0.2\t0.3\n", encoding="utf-8")
    with pytest.raises(ValueError, match="declares 4 genomes"):
        read_triangle(path)


def test_a_malformed_triangle_row_is_refused(tmp_path):
    import sys as _sys
    _sys.path.insert(0, str(SCRIPTS))
    from lineage_io import read_triangle

    path = tmp_path / "bad.txt"
    path.write_text("\t3\na\nb\t0.1\t0.9\nc\t0.2\t0.3\n", encoding="utf-8")
    with pytest.raises(ValueError, match="carries 2 distances"):
        read_triangle(path)


def test_reordering_distances_matches_a_square_permutation():
    """mash sketches in the order it is given, so this is normally a no-op.
    It is still done explicitly: a divergence would mispair every distance
    and no downstream check would reveal it."""
    import sys as _sys
    _sys.path.insert(0, str(SCRIPTS))
    from lineage_io import reorder_condensed
    from scipy.spatial.distance import squareform

    rng = np.random.default_rng(4)
    points = rng.random((10, 2))
    square = np.abs(points[:, None, :] - points[None, :, :]).sum(axis=2)
    np.fill_diagonal(square, 0.0)
    condensed = squareform(square, checks=False)
    names = [f"g{i}" for i in range(10)]
    target = list(rng.permutation(names))

    moved = reorder_condensed(condensed, names, target)
    index = [names.index(name) for name in target]
    assert np.array_equal(moved, squareform(square[np.ix_(index, index)], checks=False))
    assert reorder_condensed(condensed, names, names) is condensed


def test_pair_blocks_cover_every_pair_exactly_once():
    import sys as _sys
    _sys.path.insert(0, str(SCRIPTS))
    from lineage_io import iter_pair_blocks

    n = 9
    condensed = np.arange(n * (n - 1) // 2, dtype=np.float64)
    seen = []
    for i, partners, distances in iter_pair_blocks(condensed, n):
        assert partners.min() > i
        seen.extend(zip([i] * len(partners), partners.tolist()))
    assert len(seen) == n * (n - 1) // 2
    assert len(set(seen)) == len(seen)


def test_sharing_means_both_members_carry_the_determinant():
    """The two groups are not a carrier/non-carrier split: a pair of one
    carrier and one non-carrier counts as NOT sharing. That is the right
    reading of the question, and it must not drift."""
    import sys as _sys
    _sys.path.insert(0, str(SCRIPTS))
    from lineage_io import pair_group_distances

    # three isolates, carriers = {0, 1}; pairs (0,1) (0,2) (1,2)
    condensed = np.array([0.1, 0.5, 0.6])
    sharing, apart = pair_group_distances(condensed, 3, np.array([True, True, False]))
    assert sharing.tolist() == [0.1]
    assert sorted(apart.tolist()) == [0.5, 0.6]


def test_containment_separates_splitting_from_merging():
    """A lineage properly contains several STs; an ST split across lineages is
    a real error. One agreement score conflates the two, so they are counted
    separately and this checks the counting."""
    validator = load_module("15_lineage_validate.py")
    inner = pd.Series(["ST1", "ST1", "ST2", "ST3"])
    outer = pd.Series(["L1", "L1", "L1", "L2"])
    result = validator.containment(inner, outer)
    assert result["inner_split_across_outer"] == 0
    assert result["outer_merging_inner"] == 1

    split_inner = pd.Series(["ST1", "ST1"])
    split_outer = pd.Series(["L1", "L2"])
    split = validator.containment(split_inner, split_outer)
    assert split["inner_split_across_outer"] == 1


# --------------------------------------------------------------------------
# The pilot result
# --------------------------------------------------------------------------
def test_assignments_cover_exactly_the_evaluated_isolates(cfg, assignments):
    """Lineages must be defined on the same population the M4 baseline was
    scored on, or the M7 split will not line up with the baseline."""
    with (PROJECT_ROOT / "configs" / "amrfinder.yaml").open(encoding="utf-8") as handle:
        amr_cfg = yaml.safe_load(handle)
    matrix = pd.read_csv(PROJECT_ROOT / amr_cfg["outputs"][
        "feature_matrix"].format(manifest="pilot"))
    assert set(assignments["assembly_id"]) == set(matrix["assembly_id"])
    assert not assignments["assembly_id"].duplicated().any()


def test_no_sequence_type_is_split_across_lineages(assignments):
    """The C4 result the method selection rests on. Lineages may merge STs --
    that is what a clonal complex is -- but splitting one means the clustering
    is cutting through a clonal group."""
    split = assignments.groupby("sequence_type")["lineage"].nunique()
    offenders = split[split > 1]
    assert offenders.empty, f"sequence types split across lineages: {dict(offenders)}"


def test_cluster_structure_satisfies_the_declared_requirements(cfg, assignments):
    sizes = assignments["lineage"].value_counts()
    limits = cfg["criteria"]["C2_structure"]["thresholds"]
    assert sizes.iloc[0] / len(assignments) <= limits["max_largest_cluster_fraction"]
    assert (sizes >= 5).sum() >= limits["min_clusters_with_at_least_5"]


def test_threshold_sweep_covers_all_three_linkages(cfg):
    path = PROJECT_ROOT / cfg["outputs"]["threshold_sensitivity"].format(manifest="pilot")
    if not path.exists():
        pytest.skip("no sweep")
    sweep = pd.read_csv(path)
    assert set(sweep["linkage"]) == {"single", "average", "complete"}
    # The roadmap forbids asserting a single correct cutoff, so the sweep has
    # to be broad enough to show the alternatives.
    assert sweep["threshold"].nunique() >= 20
    assert sweep.groupby("linkage")["n_clusters"].nunique().min() > 1


def test_phenotype_confounding_is_low_at_every_threshold(cfg):
    """C5 must hold as a property of the data, not of the cutoff chosen. If
    some threshold produced lineages strongly tied to phenotype, the selection
    rule would be the only thing standing between us and a leaking split."""
    path = PROJECT_ROOT / cfg["outputs"]["threshold_sensitivity"].format(manifest="pilot")
    if not path.exists():
        pytest.skip("no sweep")
    sweep = pd.read_csv(path)
    assert sweep["ami_vs_phenotype"].max() < 0.25, (
        f"highest AMI against phenotype is {sweep['ami_vs_phenotype'].max():.4f}"
    )


def test_the_validation_audit_records_a_verdict_for_every_gated_criterion(cfg):
    path = PROJECT_ROOT / cfg["outputs"]["validation_audit"].format(manifest="pilot")
    if not path.exists():
        pytest.skip("no validation audit")
    text = path.read_text(encoding="utf-8")
    for criterion in cfg["gate"]["pilot_must_pass"]:
        assert criterion in text, f"{criterion} has no verdict in the audit"
    # The refuted pre-registered expectation must stay on the record.
    assert "NOT SUPPORTED" in text
    # And the honest limits must not be quietly dropped.
    assert "underpowered" in text or "not demonstrated" in text


def test_the_audit_states_that_pilot_labels_do_not_carry_to_the_full_cohort(cfg):
    """Adding 8,075 genomes will merge and split these groups, so L001 here is
    not L001 there. Anyone reusing the file needs to know that."""
    path = PROJECT_ROOT / cfg["outputs"]["validation_audit"].format(manifest="pilot")
    if not path.exists():
        pytest.skip("no validation audit")
    assert "do NOT carry over" in path.read_text(encoding="utf-8")


# --------------------------------------------------------------------------
# The evaluated population
# --------------------------------------------------------------------------
def test_population_is_manifest_order_restricted_to_qc_pass(tmp_path):
    """Order is not cosmetic: scipy numbers clusters by first appearance, so a
    reordered population gives the same partition under permuted labels and
    L001 stops meaning what it meant in an earlier run."""
    import sys as _sys
    _sys.path.insert(0, str(SCRIPTS))
    from lineage_io import resolve_population

    manifest = tmp_path / "m.tsv"
    manifest.write_text(
        "biosample_id\tassembly_id\n"
        "S1\tGCA_000000003.1\nS2\tGCA_000000001.1\nS3\tGCA_000000002.1\n",
        encoding="utf-8",
    )
    qc = tmp_path / "qc.csv"
    # Deliberately written in sorted order, which is NOT the manifest order --
    # this is the exact situation in the repository.
    qc.write_text(
        "assembly_id,phenotype,source_database,number_of_contigs,qc_pass\n"
        "GCA_000000001.1,resistant,NARMS,100,True\n"
        "GCA_000000002.1,susceptible,NARMS,200,False\n"
        "GCA_000000003.1,susceptible,PATRIC,300,True\n",
        encoding="utf-8",
    )

    table, attrition = resolve_population(manifest, qc)
    assert table["assembly_id"].tolist() == ["GCA_000000003.1", "GCA_000000001.1"]
    assert table["phenotype"].tolist() == ["susceptible", "resistant"]
    assert attrition["manifest"] == 3
    assert attrition["qc_failures"] == 1
    assert attrition["absent_from_qc"] == 0
    assert attrition["evaluated"] == 2


def test_population_reports_isolates_it_could_not_measure(tmp_path):
    """A cohort that quietly shrank -- because a download failed, say -- would
    make any later comparison meaningless, so the attrition is returned."""
    import sys as _sys
    _sys.path.insert(0, str(SCRIPTS))
    from lineage_io import resolve_population

    manifest = tmp_path / "m.tsv"
    manifest.write_text(
        "biosample_id\tassembly_id\nS1\tGCA_000000001.1\nS2\tGCA_000000009.1\n",
        encoding="utf-8",
    )
    qc = tmp_path / "qc.csv"
    qc.write_text(
        "assembly_id,phenotype,source_database,number_of_contigs,qc_pass\n"
        "GCA_000000001.1,resistant,NARMS,100,True\n",
        encoding="utf-8",
    )
    table, attrition = resolve_population(manifest, qc)
    assert attrition["absent_from_qc"] == 1
    assert attrition["absent_examples"] == ["GCA_000000009.1"]
    assert len(table) == 1


def test_the_population_matches_what_the_feature_matrix_holds(cfg):
    """The feature matrix is script 09's output and defines the population the
    M4 baseline was scored on. Deriving it from QC instead must give the same
    isolates in the same order, or the lineages stop lining up with M4."""
    import sys as _sys
    _sys.path.insert(0, str(SCRIPTS))
    from lineage_io import resolve_population

    with (PROJECT_ROOT / "configs" / "amrfinder.yaml").open(encoding="utf-8") as handle:
        amr_cfg = yaml.safe_load(handle)
    matrix_path = PROJECT_ROOT / amr_cfg["outputs"]["feature_matrix"].format(
        manifest="pilot")
    qc_path = PROJECT_ROOT / amr_cfg["outputs"]["qc_table"].format(
        manifest="pilot")
    manifest_path = PROJECT_ROOT / "data" / "metadata" / "pilot_manifest.tsv"
    if not matrix_path.exists() or not qc_path.exists():
        pytest.skip("no pilot feature matrix")

    table, _ = resolve_population(
        manifest_path, qc_path, bool(amr_cfg["qc"]["exclude_failures"]))
    matrix = pd.read_csv(matrix_path)
    assert table["assembly_id"].tolist() == matrix["assembly_id"].tolist()
    assert (
        table.set_index("assembly_id")["phenotype"].tolist()
        == matrix.set_index("assembly_id")["phenotype"].tolist()
    )


def test_the_registered_criterion_governs_at_every_scale(cfg):
    """The supplementary assessment must never displace the registered one.

    An earlier version of structural_criteria returned the supplementary
    thresholds for non-pilot manifests, which would have let a post-pilot
    addition choose the operating point and so override the registered
    criterion indirectly.
    """
    import sys as _sys
    _sys.path.insert(0, str(SCRIPTS))
    from lineage_io import (
        registered_criteria,
        structural_criteria,
        supplementary_criteria,
    )

    registered = registered_criteria(cfg)
    assert registered == cfg["criteria"]["C2_structure"]["thresholds"]
    for manifest in ("pilot", "full"):
        limits, scale_free = structural_criteria(cfg, manifest)
        assert limits == registered, f"{manifest} does not use the registered limits"
        assert scale_free is False

    supplementary = supplementary_criteria(cfg)
    assert supplementary is not None
    assert supplementary != registered


def test_the_supplementary_assessment_is_not_claimed_as_preregistered(cfg):
    """It was added after the pilot was validated. Post-pilot and pre-cohort is
    a weaker claim than preregistration and must not be reported as stronger."""
    block = cfg["criteria"]["C2_S_structure_supplementary"]
    assert block["status"] == "supplementary_post_pilot_not_registered"
    assert block["governs_gate"] is False
    assert "C2_S_structure_supplementary" not in cfg["gate"]["pilot_must_pass"]

    audit = PROJECT_ROOT / cfg["outputs"]["validation_audit"].format(manifest="pilot")
    if not audit.exists():
        pytest.skip("no validation audit")
    text = audit.read_text(encoding="utf-8")
    assert "NOT A REGISTERED CRITERION" in text
    assert "NOT preregistered" in text
    # The misleading commit title must be disclosed, not quietly dropped.
    assert "used the wrong word" in text
    # And the two results must be reported separately.
    assert "REGISTERED RESULT:" in text and "SUPPLEMENTARY RESULT:" in text


def test_the_audit_states_how_the_two_structural_rules_relate(cfg):
    """The direction matters and I got it wrong by assertion: the supplementary
    assessment is more permissive than the registered one, not stricter. The
    audit must compute that rather than claim it."""
    audit = PROJECT_ROOT / cfg["outputs"]["validation_audit"].format(manifest="pilot")
    if not audit.exists():
        pytest.skip("no validation audit")
    text = audit.read_text(encoding="utf-8")
    assert "HOW THE TWO RELATE" in text
    assert "registered only, not supplementary" in text
    assert "supplementary only, not registered" in text


def test_c3_is_not_passed_on_an_in_process_check_alone(cfg):
    """C3 registers "byte-identical cluster assignments across two independent
    runs". Two calls inside one process do not establish that, and must not
    earn a pass: they cannot see a different matrix read from disk, label
    numbering that follows iteration order, or PYTHONHASHSEED sensitivity."""
    requirement = cfg["criteria"]["C3_reproducibility"]["requirement"]
    assert "independent runs" in requirement

    source = (SCRIPTS / "15_lineage_validate.py").read_text(encoding="utf-8")
    # Absent a recorded cross-process result, the verdict must not be a pass.
    assert 'verdicts["C3_reproducibility"] = "not demonstrated' in source
    assert "cross_process_determinism" in source


def test_the_determinism_check_moves_the_reference_aside(cfg):
    """A stale output must not be able to produce a false pass. This happened:
    a hash comparison reported IDENTICAL against the previous run's file,
    which was still on disk because the run under test had crashed."""
    source = (SCRIPTS / "14_lineage_cluster.py").read_text(encoding="utf-8")
    assert "assignments.rename(stash)" in source, "reference is not moved aside"
    assert "PYTHONHASHSEED" in source, "the re-run does not vary the hash seed"
    # And it must not pass the flag to its own child, which would recurse.
    i = source.index("def _verify_determinism")
    body = source[i:source.index("\ndef ", i + 10)]
    assert "--verify-determinism" not in body, "the child would recurse"


def test_the_pilot_determinism_result_is_recorded(cfg):
    """If the pilot summary claims cross-process determinism, both hashes must
    be present and equal -- a claim with nothing behind it is worse than none."""
    import json
    summary = (PROJECT_ROOT / "data/interim/lineage/sketch_pilot"
               / "cluster_summary.json")
    if not summary.exists():
        pytest.skip("no pilot cluster summary")
    cpd = json.loads(summary.read_text(encoding="utf-8")).get(
        "cross_process_determinism")
    if not cpd:
        pytest.skip("cross-process check not run for the pilot")
    assert cpd["identical"] is True
    assert cpd["reference_sha256"] == cpd["rerun_sha256"]
    assert len(cpd["reference_sha256"]) == 64


def test_unverified_accessions_are_excluded_from_the_population():
    """The cohort is the VERIFIED cohort. Two of the 8,172 manifest accessions
    did not verify -- one biosample mismatch, one organism mismatch -- and all
    8,172 were downloaded, because the downloader works from the manifest. An
    organism mismatch may not be E. coli, which in a mash distance matrix does
    not merely add a row: it can move a cluster boundary."""
    import sys as _sys
    _sys.path.insert(0, str(SCRIPTS))
    from lineage_io import resolve_population

    manifest = PROJECT_ROOT / "data/metadata/pilot_manifest.tsv"
    qc = PROJECT_ROOT / "data/interim/assembly_qc_pilot.csv"
    verification = PROJECT_ROOT / "data/metadata/accession_verification.csv"
    if not (manifest.exists() and qc.exists() and verification.exists()):
        pytest.skip("pilot inputs absent")

    table, attrition = resolve_population(
        manifest, qc, verification_path=verification)
    # The pilot's accessions all verified, so this must not change it.
    assert attrition["unverified"] == 0
    assert attrition["verified"] == attrition["manifest"]
    assert attrition["evaluated"] == len(table)
    assert "unverified_reasons" in attrition


def test_a_missing_verification_column_is_refused_not_guessed(tmp_path):
    """An earlier draft fell back to the last column of the file. The real
    table has 21 columns and no 'status'; the last one happens to be the right
    one today, and a column appended later would silently redefine the
    population."""
    import sys as _sys
    _sys.path.insert(0, str(SCRIPTS))
    from lineage_io import resolve_population

    manifest = tmp_path / "m.tsv"
    manifest.write_text("assembly_id\nGCA_1\n", encoding="utf-8")
    qc = tmp_path / "qc.csv"
    qc.write_text(
        "assembly_id,qc_pass,phenotype,source_database,number_of_contigs\n"
        "GCA_1,True,resistant,test,100\n", encoding="utf-8")
    bad = tmp_path / "ver.csv"
    bad.write_text("assembly_id,something_else\nGCA_1,ok\n", encoding="utf-8")

    with pytest.raises(ValueError, match="no 'verification' column"):
        resolve_population(manifest, qc, verification_path=bad)


def test_the_reconciliation_chain_is_one_population_per_step(cfg):
    """Counting QC-passing over the manifest while counting clustered over the
    verified cohort would differ by exactly the unverified isolates, reporting
    an imbalance that is not one -- which teaches a reader to ignore the line."""
    audit = PROJECT_ROOT / cfg["outputs"]["validation_audit"].format(manifest="pilot")
    if not audit.exists():
        pytest.skip("no validation audit")
    text = audit.read_text(encoding="utf-8")
    assert "less failed verification" in text
    assert "verified cohort" in text
    assert "the population handed to clustering" in text
    source = (SCRIPTS / "15_lineage_validate.py").read_text(encoding="utf-8")
    assert 'qc_all["assembly_id"].isin(verified_ids)' in source, (
        "QC-passing must be counted over the verified cohort")


def test_the_audit_header_does_not_claim_nothing_was_added(cfg):
    """The header used to say "Nothing was added or reworded after seeing a
    result". That is true of the six registered criteria and false of C2-S,
    which sits in the same report -- so as a blanket statement it misleads
    exactly where the reader most needs precision."""
    audit = PROJECT_ROOT / cfg["outputs"]["validation_audit"].format(manifest="pilot")
    if not audit.exists():
        pytest.skip("no validation audit")
    head = audit.read_text(encoding="utf-8")[:3000]
    assert "TWO CLASSES OF EVIDENCE" in head
    assert "REGISTERED." in head and "SUPPLEMENTARY." in head
    assert "NOT preregistered" in head
    # The unqualified claim must be gone.
    assert "Nothing was added or" not in head


def test_the_registered_criteria_contain_no_threshold_or_selection_rule():
    """Checked against the registration commit, not from memory. 656e71e
    registered criteria and pinned tools and said it carried "no method
    selected". Treating the selection procedure or 0.011500 as pre-specified
    would claim an authority neither has."""
    import subprocess
    registered = subprocess.run(
        ["git", "show", "656e71e:configs/lineage.yaml"],
        cwd=str(PROJECT_ROOT), capture_output=True, text=True,
    )
    if registered.returncode != 0:
        pytest.skip("registration commit not reachable")
    text = registered.stdout
    assert "no method selected" in text
    # No selected threshold, and no selection objective, in the registration.
    assert "0.0115" not in text
    assert "ami_vs_st" not in text
    assert "selection_rule" not in text


def test_the_selected_threshold_is_not_a_constant_in_the_repository():
    """0.011500 is the argmax the procedure returns, recomputed every run. If
    it were ever hardcoded, the procedure would stop being the thing that
    chooses and the audit's account of it would become false."""
    # Only where the number could act as an INPUT: the selector and the
    # configs. scripts/15 is a reporter and necessarily discusses the value,
    # which is the opposite of hardcoding it.
    offenders = []
    for path in (SCRIPTS / "13_lineage_evaluate.py",
                 SCRIPTS / "14_lineage_cluster.py",
                 SCRIPTS / "lineage_io.py"):
        if not path.exists():
            continue
        body = path.read_text(encoding="utf-8")
        for marker in ("0.0115", "0.011500"):
            if marker in body:
                offenders.append(f"{path.name} contains {marker}")

    # In the configs the distinction is numeric value versus prose: a
    # hardcoded threshold parses as a float, while the Stage 2 record
    # legitimately DISCUSSES the value in documentation strings.
    def floats(node):
        if isinstance(node, float):
            yield node
        elif isinstance(node, dict):
            for v in node.values():
                yield from floats(v)
        elif isinstance(node, list):
            for v in node:
                yield from floats(v)

    for path in (PROJECT_ROOT / "configs").glob("*.yaml"):
        parsed = yaml.safe_load(path.read_text(encoding="utf-8"))
        for value in floats(parsed):
            if abs(value - 0.0115) < 1e-12:
                offenders.append(f"{path.name} holds {value} as a number")
    assert not offenders, "; ".join(offenders)


def test_the_sensitivity_analysis_cannot_override_the_selection():
    """It is computed after the operating point is fixed, written to its own
    file, and absent from the gate."""
    source = (SCRIPTS / "14_lineage_cluster.py").read_text(encoding="utf-8")
    sens_at = source.index("sensitivity analysis at a fixed threshold")
    best_at = source.index('best = usable.loc[usable["ami_vs_st"].idxmax()]')
    assert best_at < sens_at, "the sensitivity block must come after selection"
    assert "_sensitivity.csv" in source, "it must write to its own file"
    # The selection must not read anything the sensitivity block produces.
    # Matched as an identifier, not as the English word -- the C3 comment
    # legitimately says "sensitivity to PYTHONHASHSEED".
    import re
    selection = source[best_at:sens_at]
    uses = re.findall(r"sensitivity\s*[\[=.]|args\.sensitivity", selection)
    assert not uses, f"selection reads the sensitivity analysis: {uses}"


def test_c1_is_not_restated_per_threshold(cfg):
    """C1 compares pairwise distances against determinant labels and never
    sees a cluster, so it is identical under any threshold. Reporting it twice
    would manufacture a difference that does not exist."""
    audit = PROJECT_ROOT / cfg["outputs"]["validation_audit"].format(manifest="pilot")
    if not audit.exists():
        pytest.skip("no validation audit")
    text = audit.read_text(encoding="utf-8")
    if "SENSITIVITY ANALYSIS AT" not in text:
        pytest.skip("no sensitivity analysis recorded")
    assert "C1: identical under both" in text
    assert "REGISTRATION SCOPE" in text
    assert "NOT registered:" in text


# --------------------------------------------------------------------------
# Stage 1 integrity, Stage 2 honesty, and selector stability.
#
# The first of these caught a real regression: separating C2 from C2-S had
# silently dropped C2_structure's registered `why` field. Comparing parsed
# values against the registration commit is the only check that would have
# noticed, since the thresholds themselves were untouched.
# --------------------------------------------------------------------------

def _registered_config():
    import subprocess
    result = subprocess.run(
        ["git", "show", "656e71e:configs/lineage.yaml"],
        cwd=str(PROJECT_ROOT), capture_output=True, text=True,
    )
    if result.returncode != 0:
        pytest.skip("registration commit not reachable")
    return yaml.safe_load(result.stdout)


def test_stage_1_registration_is_unchanged(cfg):
    """Every registered criterion, the gate and the pinned tools must match
    656e71e exactly -- not merely in their thresholds. A dropped `why` or a
    reworded question is a change to the pre-specification."""
    registered = _registered_config()
    for name, body in registered["criteria"].items():
        assert cfg["criteria"].get(name) == body, (
            f"{name} differs from its registration in 656e71e"
        )
    assert cfg["gate"] == registered["gate"]
    assert cfg["tool"]["packages"] == registered["tool"]["packages"]


def test_anything_added_since_registration_declares_itself(cfg):
    """A criterion the registration does not contain must say what it is, so
    it cannot be read as pre-specified."""
    registered = _registered_config()
    for name in set(cfg["criteria"]) - set(registered["criteria"]):
        body = cfg["criteria"][name]
        assert body.get("status", "").startswith("supplementary")
        assert body.get("governs_gate") is False


def test_the_stage_2_record_states_its_true_historical_status(cfg):
    """It is retrospective documentation, post-pilot and pre-full-cohort. Each
    of those claims is weaker than preregistration and must be present."""
    record = cfg["stage_2_record"]
    assert record["status"] == "retrospective_documentation_not_preregistration"
    text = " ".join(record["what_this_is"]).lower()
    assert "selected no method" in text
    assert "never completed" in text
    assert "already existed" in text
    assert "retrospective documentation" in text
    assert "no full-cohort result has informed" in text
    # It must not claim the stronger word for itself.
    assert "preregistration" in text or "preregistered" in text, (
        "the record should name preregistration in order to disclaim it")
    assert record["procedure"]["step_1_candidate_grid"]["total_settings"] == 180


def test_the_stage_2_record_matches_the_selector_it_documents(cfg):
    """Documentation that drifts from the code is worse than none. The exact
    selection expression, the linkages and the grid must still be what the
    selector contains."""
    record = cfg["stage_2_record"]
    source = (SCRIPTS / "14_lineage_cluster.py").read_text(encoding="utf-8")

    assert record["version"]["selection_expression"] in source
    grid = record["procedure"]["step_1_candidate_grid"]
    assert tuple(grid["linkages"]) == ("single", "average", "complete")
    assert "LINKAGES = (\"single\", \"average\", \"complete\")" in source
    assert "np.linspace(args.min_threshold, args.max_threshold, args.steps)" in source
    # the documented grid endpoints and step count are the code's defaults
    assert 'default=0.0005' in source
    assert 'default=0.030' in source
    assert 'default=60' in source


def test_the_documented_tie_break_is_what_pandas_actually_does():
    """The record claims ties resolve to the first row in sweep order: single
    before average before complete, lowest threshold within a linkage. That is
    an observed behaviour, not a documented guarantee, so it is re-observed
    here rather than trusted."""
    rows = []
    for method in ("single", "average", "complete"):
        for threshold in (0.001, 0.002, 0.003):
            rows.append({"linkage": method, "threshold": threshold,
                         "ami_vs_st": 0.5})
    sweep = pd.DataFrame(rows)
    usable = sweep[sweep["threshold"] > 0.001]      # filtering keeps the index
    best = usable.loc[usable["ami_vs_st"].idxmax()]
    assert best["linkage"] == "single"
    assert best["threshold"] == 0.002


def test_no_candidate_setting_is_silently_skipped():
    """The record states there is no try/except inside the sweep, so a failing
    setting aborts the run rather than vanishing from the candidate pool. A
    silently dropped candidate would move the argmax with no record of why."""
    source = (SCRIPTS / "14_lineage_cluster.py").read_text(encoding="utf-8")
    start = source.index("    rows = []")
    end = source.index("sweep = pd.DataFrame(rows)")
    assert "try" not in source[start:end]
    assert "except" not in source[start:end]
    # And an empty candidate pool must refuse rather than choose.
    assert "No setting satisfies C2" in source
    assert "return 1" in source


def test_na_fail_reasons_do_not_fake_a_qc_disagreement():
    """On a pandas string column NA != NA propagates NA, not False, so a naive
    comparison of two IDENTICAL qc_fail_reasons columns reported 95 of 100
    rows differing and the audit declared a disagreement that did not exist.
    A false alarm in an integrity check is worse than no check."""
    a = pd.DataFrame({"qc_fail_reasons": pd.array([None, "contigs>500"], dtype="string")})
    b = pd.DataFrame({"qc_fail_reasons": pd.array([None, "contigs>500"], dtype="string")})
    naive = int((a["qc_fail_reasons"].astype(str)
                 == b["qc_fail_reasons"].astype(str)).sum())
    fixed = int((a["qc_fail_reasons"].fillna("").astype(str)
                 == b["qc_fail_reasons"].fillna("").astype(str)).sum())
    assert naive < 2, "if this now passes naively, the guard below is unnecessary"
    assert fixed == 2, "fillna must make identical columns compare equal"

    source = (SCRIPTS / "15_lineage_validate.py").read_text(encoding="utf-8")
    assert 'qc_fail_reasons"].fillna("")' in source, (
        "the audit must fillna before comparing fail reasons")


def test_the_comparability_section_reads_the_right_way_round(cfg):
    """The pilot deliberately reserves slots for the most fragmented
    assemblies, but those FAIL QC and never reach clustering -- so among
    clustered isolates the pilot is the NARROWER population and its C6 was the
    less stringent test. Stating it backwards would make the pilot look more
    stringent than it was."""
    audit = PROJECT_ROOT / cfg["outputs"]["validation_audit"].format(manifest="pilot")
    if not audit.exists():
        pytest.skip("no validation audit")
    text = audit.read_text(encoding="utf-8")
    if "POPULATION COMPARABILITY" not in text:
        pytest.skip("comparability section needs both QC tables")
    # The audit is hard-wrapped, so phrases span line breaks: normalise
    # whitespace before matching rather than testing the wrap points.
    flat = " ".join(text.split())
    assert "WIDER range of assembly quality" in flat
    assert "less stringent test of the two" in flat
    assert "FAILED QC and never reached clustering" in flat


# --------------------------------------------------------------------------
# C6 statistics. Written by hand because statsmodels is not a pinned
# dependency, so they are verified against cases with known answers rather
# than trusted.
# --------------------------------------------------------------------------

def test_subset_condensed_matches_squareform():
    """The fast path must agree with the obvious slow one. squareform on the
    full cohort would allocate 0.53 GB, which is why the fast path exists."""
    import sys as _sys
    _sys.path.insert(0, str(SCRIPTS))
    from lineage_io import subset_condensed
    from scipy.spatial.distance import squareform

    rng = np.random.default_rng(11)
    for n, keep in ((9, [0, 3, 4, 8]), (12, [1, 2, 5, 6, 7, 11]),
                    (6, [0, 1, 2, 3, 4, 5]), (5, [2, 4])):
        condensed = rng.random(n * (n - 1) // 2)
        square = squareform(condensed)
        expected = squareform(square[np.ix_(keep, keep)], checks=False)
        assert np.allclose(subset_condensed(condensed, n, keep), expected)


def test_subset_condensed_refuses_an_unsorted_subset():
    """The condensed layout is defined for i < j, so an unsorted subset would
    read the wrong cells and return plausible nonsense rather than fail."""
    import sys as _sys
    _sys.path.insert(0, str(SCRIPTS))
    from lineage_io import subset_condensed

    with pytest.raises(ValueError, match="strictly increasing"):
        subset_condensed(np.zeros(3), 3, [1, 0])
    with pytest.raises(ValueError, match="outside the matrix"):
        subset_condensed(np.zeros(3), 3, [0, 7])


def test_odds_ratio_ci_keeps_the_registered_statistic():
    """The interval is added beside the registered odds ratio, not instead of
    it. scipy's conditional estimator gives a different point estimate, and
    swapping it in would silently move a registered number."""
    import sys as _sys
    _sys.path.insert(0, str(SCRIPTS))
    from lineage_io import odds_ratio_ci
    from scipy.stats import fisher_exact

    table = [[8, 16], [12, 59]]
    fisher_or, fisher_p = fisher_exact(table)
    result = odds_ratio_ci(table)
    assert result["odds_ratio"] == pytest.approx(fisher_or)
    assert result["p_value"] == pytest.approx(fisher_p)
    assert result["n"] == 95
    assert result["ci_low"] < result["odds_ratio"] < result["ci_high"]


def test_odds_ratio_ci_reports_no_finite_interval_on_a_zero_cell():
    """A zero cell makes the sample odds ratio unbounded on one side. Printing
    a finite-looking interval there would misstate the evidence."""
    import sys as _sys
    _sys.path.insert(0, str(SCRIPTS))
    from lineage_io import odds_ratio_ci

    result = odds_ratio_ci([[0, 10], [5, 5]])
    assert result["ci_low"] is None and result["ci_high"] is None
    assert "zero cell" in result["ci_note"]


def test_mantel_haenszel_recovers_a_known_common_odds_ratio():
    """Three strata built with an odds ratio of exactly 4 and different
    baseline rates must come back as 4."""
    import sys as _sys
    _sys.path.insert(0, str(SCRIPTS))
    from lineage_io import mantel_haenszel

    tables = [[[40, 10], [20, 20]], [[60, 20], [15, 20]], [[16, 8], [10, 20]]]
    result = mantel_haenszel(tables)
    assert result["odds_ratio"] == pytest.approx(4.0)
    assert result["n_strata_used"] == 3
    assert result["ci_low"] < 4.0 < result["ci_high"]
    assert result["p_value"] < 0.001


def test_mantel_haenszel_undoes_confounding_the_crude_estimate_shows():
    """Every stratum has an odds ratio of 1 while the pooled table does not.
    This is the case the stratified estimate exists to catch -- a structural
    effect masquerading as a technical one."""
    import sys as _sys
    _sys.path.insert(0, str(SCRIPTS))
    from lineage_io import mantel_haenszel, odds_ratio_ci

    tables = [[[90, 10], [9, 1]], [[10, 90], [1, 9]]]
    for table in tables:
        assert odds_ratio_ci(table)["odds_ratio"] == pytest.approx(1.0)
    assert mantel_haenszel(tables)["odds_ratio"] == pytest.approx(1.0)


def test_mantel_haenszel_single_stratum_matches_the_unstratified_estimate():
    import sys as _sys
    _sys.path.insert(0, str(SCRIPTS))
    from lineage_io import mantel_haenszel, odds_ratio_ci

    table = [[8, 16], [12, 59]]
    assert (mantel_haenszel([table])["odds_ratio"]
            == pytest.approx(odds_ratio_ci(table)["odds_ratio"]))


def test_mantel_haenszel_says_not_estimable_rather_than_guessing():
    """An uninformative set of strata must report that it cannot be estimated,
    not return a number or an absence of association."""
    import sys as _sys
    _sys.path.insert(0, str(SCRIPTS))
    from lineage_io import mantel_haenszel

    result = mantel_haenszel([[[2, 0], [3, 0]], [[1, 0], [4, 0]]])
    assert result["odds_ratio"] is None
    assert "not estimable" in result["note"]


def test_the_audit_does_not_read_nonsignificance_as_no_association(cfg):
    """Point 7 of the review. A p above 0.05 with an interval reaching 7-fold
    is an unresolved question, not evidence of absence, and the audit must say
    so in those terms."""
    audit = PROJECT_ROOT / cfg["outputs"]["validation_audit"].format(manifest="pilot")
    if not audit.exists():
        pytest.skip("no validation audit")
    flat = " ".join(audit.read_text(encoding="utf-8").split())
    if "C6 IN DEPTH" not in flat:
        pytest.skip("no C6 analysis recorded")
    assert "does NOT support a claim that fragmentation is unassociated" in flat
    assert "fails to resolve the question" in flat
    # and the required evidence is all present
    assert "ACQUISITION-LEVEL ENRICHMENT IS NOT THE EVALUATED POPULATION" in flat
    assert "FAILED QC and were excluded before clustering" in flat
    assert "95% CI" in flat
    assert "SENSITIVITY TO THE QC EXCLUSION THRESHOLD" in flat
    assert "CONDITIONED ON POPULATION STRUCTURE" in flat
    assert "PHENOTYPE-STRATIFIED QC OUTCOMES" in flat


def test_the_population_record_matches_the_code_that_builds_it(cfg):
    """The population definition is recorded in the config so a reader need not
    infer it from two counts failing to match. It must agree with what
    resolve_population actually does."""
    record = cfg["population"]
    assert record["definition"] == "verified_cohort_intersected_with_qc_passing"
    assert record["verification"]["keep_only"] == "ok"

    source = (SCRIPTS / "lineage_io.py").read_text(encoding="utf-8")
    # verification is applied BEFORE qc, as the record implies by naming the
    # verified cohort as the thing QC is counted over
    assert source.index('verdict.get(a, "missing") != "ok"') < source.index(
        'if exclude_failures:')


def test_the_audit_says_why_the_unverified_are_excluded(cfg):
    """Both excluded isolates passed QC, so verification is the sole reason
    they are out. Without that sentence a reader could assume QC had already
    removed them and conclude the verification filter is redundant."""
    source = (SCRIPTS / "15_lineage_validate.py").read_text(encoding="utf-8")
    assert "PASSED QC, so " in source
    assert "sole reason they are excluded" in source
    # and the opposite case must be handled too, not just asserted
    assert "they would " in source and "have been removed anyway" in source


def test_the_review_section_answers_all_four_questions(cfg):
    """The reviewer should not have to assemble an answer from twelve
    sections. Each question gets a heading and an answer derived from the
    measured verdicts."""
    audit = PROJECT_ROOT / cfg["outputs"]["validation_audit"].format(manifest="pilot")
    if not audit.exists():
        pytest.skip("no validation audit")
    text = audit.read_text(encoding="utf-8")
    assert "M5 REVIEW: THE FOUR QUESTIONS" in text
    for heading in (
        "1. IS THE SELECTED LINEAGE METHOD DEFENSIBLE?",
        "2. DID THE REGISTERED CRITERIA ACTUALLY PASS?",
        "3. WHICH QUESTIONS REMAIN UNRESOLVED?",
        "4. IS THE COHORT READY FOR M6 MODELLING?",
    ):
        assert heading in text, f"missing: {heading}"


def test_the_script_does_not_declare_m6_readiness(cfg):
    """The report is the decision gate. A script that printed "ready" would be
    making the call it exists to inform, from the same numbers the reviewer is
    being asked to weigh."""
    audit = PROJECT_ROOT / cfg["outputs"]["validation_audit"].format(manifest="pilot")
    if not audit.exists():
        pytest.skip("no validation audit")
    flat = " ".join(audit.read_text(encoding="utf-8").split())
    assert "This report does not answer that" in flat
    assert "What a yes would additionally require the reviewer to accept" in flat
    # No self-issued verdict on readiness.
    for claim in ("the cohort is ready for M6", "ready to proceed to M6",
                  "M6 may begin", "cleared for M6"):
        assert claim.lower() not in flat.lower(), f"self-declared: {claim}"


def test_the_review_section_carries_no_hardcoded_population_count(cfg):
    """An earlier draft said "not that 8,144 genomes were typed" in the pilot
    audit, which reports 95. A figure that is wrong for the population being
    reported is the same error class as the stale pilot literals this audit
    was rewritten to remove."""
    source = (SCRIPTS / "15_lineage_validate.py").read_text(encoding="utf-8")
    start = source.index("M5 REVIEW: THE FOUR QUESTIONS")
    end = source.index('add("NEXT STEP")')
    section = source[start:end]
    for literal in ("8,144", "8144", "8,170", "8,172"):
        assert literal not in section, (
            f"the review section hardcodes {literal}; it must come from the data")


def test_unresolved_items_are_derived_from_the_verdicts(cfg):
    """The list must grow and shrink with the measurements rather than being a
    fixed paragraph: a 'not demonstrated' criterion has to appear in it."""
    source = (SCRIPTS / "15_lineage_validate.py").read_text(encoding="utf-8")
    assert "for name in not_shown:" in source
    assert "open_items.append(" in source

    audit = PROJECT_ROOT / cfg["outputs"]["validation_audit"].format(manifest="pilot")
    if not audit.exists():
        pytest.skip("no validation audit")
    text = audit.read_text(encoding="utf-8")
    section = text[text.index("3. WHICH QUESTIONS REMAIN UNRESOLVED?"):
                   text.index("4. IS THE COHORT READY")]
    for name, verdict in [(k, v) for k, v in
                          [("C6_fragmentation_robustness", "not demonstrated")]]:
        if verdict in text:
            assert name in section, f"{name} is undemonstrated but not listed"


def test_the_staged_wsl_copy_is_recorded_but_not_wired_in():
    """The WSL copy of the assemblies is recorded so an annotation run can be
    pointed at it as a reviewable change. Until that change is made
    deliberately, no script may read it: a second copy of the genomes that
    something silently prefers is how features end up computed from stale
    assemblies."""
    cfg = yaml.safe_load(
        (PROJECT_ROOT / "configs" / "amrfinder.yaml").read_text(encoding="utf-8"))
    staged = cfg["staged_inputs"]
    assert staged["status"] == "verified_copy_not_yet_referenced_by_any_script"
    assert staged["verification"]["files_differing"] == 0
    assert staged["verification"]["files_compared"] == 8172

    # Nothing in the pipeline may reference the staged path yet.
    wsl_path = staged["genomes_wsl"]
    for script in sorted(SCRIPTS.glob("*.py")) + sorted(SCRIPTS.glob("*.sh")):
        text = script.read_text(encoding="utf-8")
        assert wsl_path not in text, (
            f"{script.name} reads the staged copy; the switch must be a "
            f"deliberate, reviewed change with a re-verification step")
        assert "staged_inputs" not in text, (
            f"{script.name} reads staged_inputs; see above")


def test_the_staged_record_warns_that_the_copy_can_go_stale():
    """Nothing keeps the second copy in step with the source, and identical
    filenames mean a stale copy fails silently rather than loudly."""
    cfg = yaml.safe_load(
        (PROJECT_ROOT / "configs" / "amrfinder.yaml").read_text(encoding="utf-8"))
    warning = cfg["staged_inputs"]["before_using_this_path"].lower()
    assert "re-verify" in warning
    assert "stale" in warning


def test_script_14_has_the_same_label_flag_as_script_13():
    """Script 14 writes a determinant column but read our own AMRFinderPlus
    output unconditionally, which covers the pilot only. The full-cohort run
    died on the missing file after script 13 had already succeeded with
    --labels portal. The flag and its default must match script 13's, so a
    cohort run cannot pick a label source by accident."""
    thirteen = (SCRIPTS / "13_lineage_evaluate.py").read_text(encoding="utf-8")
    fourteen = (SCRIPTS / "14_lineage_cluster.py").read_text(encoding="utf-8")
    flag = '"--labels", choices=("ours", "portal"), default="ours"'
    assert flag in thirteen
    assert flag in fourteen, "script 14 must offer the same flag and default"
    # The portal path must go through script 11's gate, not a second copy.
    assert "verify_portal_cache" in fourteen
    assert "load_sibling_script" in fourteen


def test_script_14_refuses_missing_own_annotation_with_an_explanation():
    """A cohort run with the default label source should say what to pass
    instead, not raise FileNotFoundError from inside pandas."""
    source = (SCRIPTS / "14_lineage_cluster.py").read_text(encoding="utf-8")
    assert "covers the pilot only" in source
    assert "--labels portal" in source


def test_the_summary_records_where_determinant_labels_came_from(cfg):
    """A False in carries_target_determinant cannot distinguish 'no
    determinant' from 'never annotated'. The brief forbids reading a missing
    annotation as proof of absence, so the counts must be recorded."""
    summary = (PROJECT_ROOT / "data" / "interim" / "lineage" / "sketch_pilot"
               / "cluster_summary.json")
    if not summary.exists():
        pytest.skip("no pilot summary")
    labels = json.loads(summary.read_text(encoding="utf-8"))["determinant_labels"]
    assert labels["flag"] in ("ours", "portal")
    assert "annotated" in labels and "unannotated" in labels
    assert labels["annotated"] + labels["unannotated"] >= labels["carriers"]
    assert "not evidence of gene absence" in labels["caveat"]


def test_the_audit_does_not_truncate_a_digest_it_calls_whole(cfg):
    """The audit printed a SHA-256 cut to 32 hex characters under the label
    "SHA-256" -- the length of an MD5, and it was mistaken for one: an MD5 of
    the same file was compared against it and read as a mismatch. A prefix is
    fine when it says it is one, as the input-checksum block does."""
    audit = PROJECT_ROOT / cfg["outputs"]["validation_audit"].format(manifest="pilot")
    if not audit.exists():
        pytest.skip("no validation audit")
    text = audit.read_text(encoding="utf-8")
    if "reference SHA-256" not in text:
        pytest.skip("no cross-process determinism recorded")
    import re
    # Every digest printed without a stated prefix length must be all 64 chars.
    block = text[text.index("reference SHA-256"):]
    block = block[:block.index("The re-run used")]
    digests = re.findall(r"\b[0-9a-f]{32,64}\b", block)
    assert digests, "no digest found to check"
    for digest in digests:
        assert len(digest) == 64, (
            f"digest printed as {len(digest)} chars under a bare SHA-256 label")
    # The honest prefix elsewhere states its length.
    assert "first 16 hex digits" in text


def test_the_determinism_child_inherits_the_label_source():
    """The C3 re-run must differ from the parent in hash seed alone. Without
    --labels the child falls back to the default source, which does not exist
    for a cohort run, so C3 would fail on a missing file and be reported as
    assignments that do not reproduce."""
    source = (SCRIPTS / "14_lineage_cluster.py").read_text(encoding="utf-8")
    start = source.index("def _verify_determinism")
    end = source.index("def ", start + 10)
    block = source[start:end]
    assert '"--labels", labels' in block, (
        "the determinism child must inherit the label source")
    assert '"--manifest", manifest' in block


def test_c4_states_no_split_count_it_has_not_measured(cfg):
    """The cohort audit printed "NOT ONE of the 62 sequence types is split
    across lineages" two lines below a computed "STs split across >1 lineage :
    50 of 1064". Both the 62 and the claim were the pilot's."""
    source = (SCRIPTS / "15_lineage_validate.py").read_text(encoding="utf-8")
    start = source.index("C4  BIOLOGICAL PLAUSIBILITY")
    end = source.index("C5  CONFOUNDING")
    section = source[start:end]
    assert "NOT ONE of the 62" not in section
    for literal in ("62 sequence types", "of 62", "1064", "1,064"):
        assert literal not in section, (
            f"C4 hardcodes {literal}; the count must come from containment()")

    for manifest in ("pilot", "full"):
        audit = PROJECT_ROOT / cfg["outputs"]["validation_audit"].format(
            manifest=manifest)
        if not audit.exists():
            continue
        text = audit.read_text(encoding="utf-8")
        import re
        found = re.search(r"STs split across >1 lineage\s*:\s*(\d+) of ([\d,]+)",
                          text)
        if not found:
            continue
        split_n = int(found.group(1))
        c4 = text[text.index("C4  BIOLOGICAL PLAUSIBILITY"):
                  text.index("C5  CONFOUNDING")]
        c4 = " ".join(c4.split())
        if split_n == 0:
            assert "Not one of the" in c4, f"{manifest}: zero splits unstated"
        else:
            # It must not claim the opposite of what it measured.
            assert "Not one of the" not in c4, (
                f"{manifest}: {split_n} STs are split but C4 says none are")
            assert f"{split_n} of the" in c4


def test_the_audit_claims_no_literature_agreement_it_has_not_checked():
    """It named L020 and L007, stated which sequence types they contain, and
    called them groupings "the E. coli literature would make". Those were pilot
    lineage identifiers; on another population the same labels hold different
    STs, so the claim travelled to whatever they happened to label."""
    source = (SCRIPTS / "15_lineage_validate.py").read_text(encoding="utf-8")
    # Comments are not output. The comment explaining why the claim was removed
    # necessarily quotes it, so check what the script EMITS, not what it says
    # about itself.
    emitted = "\n".join(
        line for line in source.splitlines()
        if not line.lstrip().startswith("#"))
    for claim in ("the E. coli literature would make",
                  "L020 groups", "L007 groups",
                  "which are the ST10 clonal complex"):
        assert claim not in emitted, f"unsupported claim still emitted: {claim}"
    # And it must not reach either audit.
    for manifest in ("pilot", "full"):
        audit = PROJECT_ROOT / "results" / "tables" / f"lineage_validation_{manifest}.txt"
        if audit.exists():
            flat = " ".join(audit.read_text(encoding="utf-8").split())
            assert "literature would make" not in flat, (
                f"{manifest}: the invented literature claim is in the report")
    # Hardcoded lineage identifiers have no place in prose at all.
    import re
    # The defect was prose asserting what a particular lineage CONTAINS. Using a
    # lineage id as an example of unstable numbering ("L001 in one run and L001
    # in another") asserts nothing about membership and is fine, so the rule is
    # a hardcoded lineage id in the same literal as a sequence-type number.
    claims = [m for m in re.findall(r'add\("[^"]*"', emitted)
              if re.search(r"\bL\d{3}\b", m)
              and re.search(r"\bST\d+\b", m)
              and "{" not in m]
    assert not claims, f"prose asserting a lineage's contents: {claims}"
    # And the disclaimer must be there instead. Checked in the rendered audit,
    # not the source: in the source it is split across adjacent string literals
    # ("No such " "correspondence is claimed here."), so a contiguous match
    # fails for a reason that has nothing to do with whether it is printed.
    shown = False
    for manifest in ("pilot", "full"):
        audit = PROJECT_ROOT / "results" / "tables" / f"lineage_validation_{manifest}.txt"
        if audit.exists():
            flat = " ".join(audit.read_text(encoding="utf-8").split())
            if "Every lineage that merges sequence types" in flat:
                assert "No such correspondence is claimed here" in flat, (
                    f"{manifest}: merges are listed with no disclaimer")
                shown = True
    assert shown, "neither audit lists merges, so the disclaimer is untested"


def test_the_gate_line_names_the_population_it_judged():
    """It printed "satisfied on the pilot" whatever --manifest was given, so
    the cohort run announced a pilot gate over 8,144 isolates."""
    source = (SCRIPTS / "15_lineage_validate.py").read_text(encoding="utf-8")
    assert "'satisfied on the pilot'" not in source
    assert 'f"  gate: ' in source
    gate = source[source.index('f"  gate: '):]
    assert "args.manifest" in gate[:260]


def test_every_registered_criterion_lands_in_a_bucket(cfg):
    """The review section printed "Registered criteria: 6" above four passed,
    one not-demonstrated and zero failed. C4's "qualified" matched no bucket,
    so the one criterion that did not cleanly pass was the one the summary
    dropped. The buckets must partition the criteria, and the section must
    show the arithmetic."""
    source = (SCRIPTS / "15_lineage_validate.py").read_text(encoding="utf-8")
    assert "other = [k for k in registered" in source, (
        "unmatched verdicts must be collected, not discarded")
    assert "UNCLASSIFIED VERDICT" in source

    import re
    for manifest in ("pilot", "full"):
        audit = PROJECT_ROOT / cfg["outputs"]["validation_audit"].format(
            manifest=manifest)
        if not audit.exists():
            continue
        text = audit.read_text(encoding="utf-8")
        if "2. DID THE REGISTERED CRITERIA ACTUALLY PASS?" not in text:
            continue
        section = text[text.index("2. DID THE REGISTERED CRITERIA ACTUALLY PASS?"):
                       text.index("3. WHICH QUESTIONS REMAIN UNRESOLVED?")]
        total = int(re.search(r"Registered criteria: (\d+)", section).group(1))
        sums = re.search(r"= (\d+) of (\d+) registered criteria accounted for",
                         section)
        assert sums, f"{manifest}: the section does not show its arithmetic"
        assert int(sums.group(1)) == total, (
            f"{manifest}: {sums.group(1)} accounted for, {total} declared")
        assert "WARNING: that does not account" not in section
        # And every criterion name must appear in the section.
        for name in cfg["gate"]["pilot_must_pass"]:
            assert name in section, f"{manifest}: {name} missing from the summary"


def test_the_gate_claim_states_its_composition(cfg):
    """It said "All six registered criteria are satisfied" while one was
    qualified and one not demonstrated, which reads as six clean passes."""
    source = (SCRIPTS / "15_lineage_validate.py").read_text(encoding="utf-8")
    assert "All six registered criteria are satisfied" not in source
    for manifest in ("pilot", "full"):
        audit = PROJECT_ROOT / cfg["outputs"]["validation_audit"].format(
            manifest=manifest)
        if not audit.exists():
            continue
        flat = " ".join(audit.read_text(encoding="utf-8").split())
        if "the gate in configs/lineage.yaml is met" not in flat:
            continue
        if "qualified or not demonstrated" in flat:
            assert "outright passes out of" in flat, (
                f"{manifest}: the gate claim hides its composition")


def test_the_strongest_compatible_association_is_measured_both_ways():
    """The audit quoted the interval's UPPER bound as the strongest compatible
    association regardless of direction. For the cohort's [0.59, 1.18] that
    read as "as strong as 1.2-fold" when 0.59 is a 1.7-fold association the
    other way -- understating what remains compatible, which is the same error
    as reading a nonsignificant result as no effect."""
    source = (SCRIPTS / "15_lineage_validate.py").read_text(encoding="utf-8")
    assert "toward_low = (1.0 / low)" in source, (
        "the far end must be computed on a ratio scale, not taken as ci_high")
    assert "protective direction" in source and "risk direction" in source

    # Reproduce the arithmetic the audit should be doing.
    for low, high, expect_fold, expect_dir in (
        (0.59, 1.18, 1.7, "protective"),
        (0.86, 7.04, 7.0, "risk"),
        (0.95, 1.02, 1.1, "protective"),
    ):
        toward_low = 1.0 / low
        strongest = max(toward_low, high)
        direction = "protective" if toward_low > high else "risk"
        assert round(strongest, 1) == expect_fold
        assert direction == expect_dir


def test_the_audit_reports_the_qc_gate_bias_it_found(cfg):
    """The cohort resolves what the pilot could not: whether the QC gate is
    phenotype-biased. A finding that confounds the evaluated population with
    the predicted outcome must be stated, not buried."""
    audit = PROJECT_ROOT / cfg["outputs"]["validation_audit"].format(manifest="full")
    if not audit.exists():
        pytest.skip("no cohort audit")
    flat = " ".join(audit.read_text(encoding="utf-8").split())
    assert "whether the QC gate is itself phenotype-biased" in flat
    import re
    found = re.search(
        r"QC failure, resistant against susceptible: odds ratio ([\d.]+) "
        r"95% CI \[([\d.]+), ([\d.]+)\] Fisher's exact p ([\d.]+)", flat)
    assert found, "the QC-bias test is not reported with its interval"
    ci_low = float(found.group(2))
    if ci_low > 1.0:
        assert "IS phenotype-biased" in flat, (
            "the interval excludes 1 but the audit does not say so plainly")
        assert "must be" in flat and "downstream" in flat


def test_a_sign_reversal_is_reported_as_one(cfg):
    """Crude 0.84 against stratified 2.13 is not a change of magnitude but of
    direction. "Strengthens the association" cannot convey that the two
    analyses disagree about which way the association runs."""
    source = (SCRIPTS / "15_lineage_validate.py").read_text(encoding="utf-8")
    assert "crossed = (crude - 1.0) * (stratified - 1.0) < 0" in source

    audit = PROJECT_ROOT / cfg["outputs"]["validation_audit"].format(manifest="full")
    if not audit.exists():
        pytest.skip("no cohort audit")
    flat = " ".join(audit.read_text(encoding="utf-8").split())
    import re
    # Anchored digits: [\d.]+ swallowed the sentence's full stop ("2.13.").
    found = re.search(r"Crude (\d+\.\d+) against stratified (\d+\.\d+)", flat)
    if not found:
        pytest.skip("no stratified estimate")
    crude, strat = float(found.group(1)), float(found.group(2))
    if (crude - 1.0) * (strat - 1.0) < 0:
        assert "OPPOSITE SIDES OF 1" in flat, (
            f"crude {crude} and stratified {strat} straddle 1 but the audit "
            f"does not say the direction disagrees")
        assert "STRENGTHENS" not in flat


def test_a_contradicted_verdict_says_so_and_is_not_rewritten(cfg):
    """Where the registered test finds nothing and the structure-controlled
    interval excludes 1, the report must say both and must not quietly adopt
    whichever answer is significant."""
    audit = PROJECT_ROOT / cfg["outputs"]["validation_audit"].format(manifest="full")
    if not audit.exists():
        pytest.skip("no cohort audit")
    text = audit.read_text(encoding="utf-8")
    flat = " ".join(text.split())
    if "THE REGISTERED VERDICT AND THIS ESTIMATE DISAGREE" not in flat:
        pytest.skip("no disagreement on this population")
    assert "Both are reported and neither is suppressed" in flat
    assert "deliberately left as it stands" in flat
    # The verdict itself must be untouched by the disagreement.
    assert "C6_fragmentation_robustness      pass (not demonstrated" in text
    # And it must reach the unresolved list.
    section = text[text.index("3. WHICH QUESTIONS REMAIN UNRESOLVED?"):
                   text.index("4. IS THE COHORT READY")]
    assert "disagrees with its own" in " ".join(section.split())


def test_the_staged_copy_records_a_measured_benefit_not_an_assumed_one():
    """The copy was made on the reasoning that removing the 9p boundary would
    pay off for the annotation run. Measurement showed the whole read is about
    two and a half minutes against a CPU-bound run of roughly 21 hours, so the
    saving is around 0.1%. The record must carry the measurement and the
    correction, not the original inference alone."""
    cfg = yaml.safe_load(
        (PROJECT_ROOT / "configs" / "amrfinder.yaml").read_text(encoding="utf-8"))
    measured = cfg["staged_inputs"]["measured_benefit"]
    for key in ("read_all_from_mnt_c_seconds", "read_all_from_ext4_seconds",
                "mnt_c_mb_per_s", "ext4_mb_per_s"):
        assert len(measured[key]) == 2, f"{key}: both passes must be kept"
    # The slower of the two ext4 passes is the honest one and must be present.
    assert max(measured["read_all_from_ext4_seconds"]) > 40
    assert "colder" in measured["method"]
    assert "immaterial" in measured["conclusion"]
    # And the speed claim must not be offered as a reason to switch the path.
    assert "do not cite speed as the reason" in measured["conclusion"]


def test_the_provenance_block_separates_recorded_from_rebuilt(cfg):
    """The command list was hand-built from the manifest name and carried no
    flags for script 14. The cohort ran it with --labels portal,
    --verify-determinism and --sensitivity-threshold; the block printed plain
    "--manifest full", and re-running that would FAIL, because --labels
    defaults to an annotation covering the pilot only."""
    source = (SCRIPTS / "15_lineage_validate.py").read_text(encoding="utf-8")
    assert "[recorded]" in source and "[rebuilt]" in source

    for manifest in ("pilot", "full"):
        audit = PROJECT_ROOT / cfg["outputs"]["validation_audit"].format(
            manifest=manifest)
        if not audit.exists():
            continue
        text = audit.read_text(encoding="utf-8")
        if "Commands, in order" not in text:
            continue
        block = text[text.index("Commands, in order"):]
        block = block[:block.index("known to")]
        assert "[recorded]" in block or "[rebuilt]" in block
        # Script 14's line must be the recorded one and must carry its flags.
        for line in block.splitlines():
            if "14_lineage_cluster.py" in line:
                assert "[recorded]" in line, (
                    "script 14's invocation is reconstructed, not recorded")
                if manifest != "pilot":
                    assert "--labels" in line, (
                        "the recorded cohort command omits --labels, so "
                        "replaying it would fail")


def test_script_14_records_the_invocation_that_produced_its_summary(cfg):
    """Provenance that cannot be replayed is not provenance."""
    source = (SCRIPTS / "14_lineage_cluster.py").read_text(encoding="utf-8")
    assert '"command": "scripts/14_lineage_cluster.py " + " ".join(sys.argv[1:])' \
        in source
    summary = (PROJECT_ROOT / "data" / "interim" / "lineage" / "sketch_full"
               / "cluster_summary.json")
    if not summary.exists():
        pytest.skip("no cohort summary")
    recorded = json.loads(summary.read_text(encoding="utf-8"))["command"]
    assert recorded.startswith("scripts/14_lineage_cluster.py")
    assert "--manifest full" in recorded
    assert "--labels portal" in recorded


def test_the_pilot_roadmap_entry_is_never_revised():
    """The acceptance list requires the pilot results preserved. Its entry says
    the full cohort was deliberately not started and names 0.011500 as the
    selected threshold -- both true when recorded. The cohort entry is a
    separate dated section, not an edit to that one."""
    import subprocess
    roadmap = PROJECT_ROOT / "docs" / "02_roadmap_v01_to_v02.md"
    current = roadmap.read_text(encoding="utf-8")

    assert "### M5 outcome (2026-12-10)" in current
    assert "### M5 outcome (2026-12-14)" in current
    assert current.index("(2026-12-10)") < current.index("(2026-12-14)")

    pilot = current[current.index("### M5 outcome (2026-12-10)"):
                    current.index("### M5 outcome (2026-12-14)")]
    # The pilot's own figures must survive intact in its own section.
    assert "0.011500" in pilot
    assert "full cohort deliberately not started" in pilot
    assert "0.9787" in pilot

    # And compared against the commit that introduced it, unchanged.
    log = subprocess.run(
        ["git", "log", "--format=%H", "-S", "### M5 outcome (2026-12-10)",
         "--", "docs/02_roadmap_v01_to_v02.md"],
        capture_output=True, text=True, cwd=PROJECT_ROOT)
    commits = [c for c in log.stdout.split() if c]
    if not commits:
        pytest.skip("cannot locate the commit that added the pilot entry")
    original = subprocess.run(
        ["git", "show", f"{commits[-1]}:docs/02_roadmap_v01_to_v02.md"],
        capture_output=True, text=True, encoding="utf-8",
        cwd=PROJECT_ROOT).stdout
    start = original.index("### M5 outcome (2026-12-10)")
    tail = original[start:]
    stop = tail.index("\n## ") if "\n## " in tail else len(tail)
    # Drop the trailing horizontal rule: the cohort entry was inserted between
    # the pilot's last line and that separator, so the rule moved below it. The
    # rule is not part of the pilot's content, and requiring it would fail on a
    # change that altered nothing the entry says.
    entry = tail[:stop].strip()
    while entry.endswith("-"):
        entry = entry.rstrip("-").rstrip()
    assert entry in current, (
        "the 2026-12-10 entry differs from the commit that introduced it")


def test_the_cohort_roadmap_entry_matches_the_audit(cfg):
    """The roadmap must not drift from the report it summarises."""
    roadmap = (PROJECT_ROOT / "docs" / "02_roadmap_v01_to_v02.md").read_text(
        encoding="utf-8")
    cohort = roadmap[roadmap.index("### M5 outcome (2026-12-14)"):]
    summary = json.loads(
        (PROJECT_ROOT / "data" / "interim" / "lineage" / "sketch_full"
         / "cluster_summary.json").read_text(encoding="utf-8"))
    assert f"{summary['threshold']:.6f}" in cohort
    assert f"{summary['structure']['n_clusters']:,}".replace(",", "") in \
        cohort.replace(",", "")
    assert f"{summary['ami_vs_st']:.4f}" in cohort
    # The two findings that bear on M7 must both be stated.
    assert "phenotype-biased" in cohort
    assert "2.13" in cohort and "opposite" in cohort.lower()
    # And it must say M6 has not started.
    assert "M6 is not started" in cohort


def test_the_m6_handoff_figures_match_the_artefacts():
    """The handoff restates findings in prose, which is where this milestone's
    defects kept appearing: a correct number in one record and a stale claim
    about it in another. Its figures must match the summary and the audit."""
    handoff = PROJECT_ROOT / "docs" / "03_m5_to_m6_handoff.md"
    assert handoff.exists(), "the M6 handoff is missing"
    text = handoff.read_text(encoding="utf-8")
    flat = " ".join(text.split())

    summary = json.loads(
        (PROJECT_ROOT / "data" / "interim" / "lineage" / "sketch_full"
         / "cluster_summary.json").read_text(encoding="utf-8"))
    c6 = summary["c6_analysis"]
    crude, mh = c6["primary"], c6["structure_stratified"]

    assert f"{summary['threshold']:.6f}" in flat
    assert f"{summary['ami_vs_st']:.4f}" in flat
    assert str(summary["structure"]["n_clusters"]) in flat
    assert str(summary["structure"]["singletons"]) in flat

    # Both C6 estimates, with their intervals, and in the right direction.
    assert f"{crude['odds_ratio']:.2f}" in flat
    assert f"[{crude['ci_low']:.2f}, {crude['ci_high']:.2f}]" in flat
    assert f"{mh['odds_ratio']:.2f}" in flat
    assert f"[{mh['ci_low']:.2f}, {mh['ci_high']:.2f}]" in flat
    assert "opposite sides of 1" in flat.lower()

    # The three findings it exists to carry.
    assert "phenotype-biased" in flat
    assert "containment does not hold" in flat.lower()
    assert "was not rewritten" in flat.lower()

    # It must not claim M6 has begun, and must not claim literature agreement.
    assert "M6 is not started" in flat
    assert "has not been performed" in flat

    # The unannotated count must match what script 14 recorded.
    assert str(summary["determinant_labels"]["unannotated"]) in flat


def test_the_handoff_does_not_soften_the_qc_finding():
    """The QC interval excludes 1. The handoff must not reduce that to a
    power caveat, which is how the pilot's version of this test read."""
    flat = " ".join((PROJECT_ROOT / "docs" / "03_m5_to_m6_handoff.md")
                    .read_text(encoding="utf-8").split())
    audit = " ".join((PROJECT_ROOT / "results" / "tables"
                      / "lineage_validation_full.txt")
                     .read_text(encoding="utf-8").split())
    import re
    found = re.search(r"odds ratio 2\.81 95% CI \[([\d.]+), ([\d.]+)\]", audit)
    assert found, "the audit's QC-bias figures have changed; update this test"
    assert "2.81" in flat and f"[{found.group(1)}, {found.group(2)}]" in flat
    assert "not a caveat about power" in flat
    assert "measured association" in flat


def test_the_review_corrects_c4_against_the_assignments_table():
    """The review reports that C4 counts MLST's untyped group as a sequence
    type. That correction is computed from the assignments table, so it can be
    checked independently of the audit code that produced the error."""
    import collections
    import csv

    review = PROJECT_ROOT / "docs" / "04_m5_review.md"
    assert review.exists(), "the M5 review draft is missing"
    flat = " ".join(review.read_text(encoding="utf-8").split())

    with (PROJECT_ROOT / "data" / "processed"
          / "lineage_assignments_full.csv").open(encoding="utf-8") as handle:
        rows = list(csv.DictReader(handle))

    lineages_of = collections.defaultdict(set)
    isolates_of = collections.Counter()
    for row in rows:
        lineages_of[row["sequence_type"]].add(row["lineage"])
        isolates_of[row["sequence_type"]] += 1

    # "-" is MLST's untyped marker, not a sequence type.
    assert "-" in lineages_of, "no untyped group; this cohort may have changed"
    untyped_span = len(lineages_of["-"])

    genuine = {st: ls for st, ls in lineages_of.items()
               if len(ls) > 1 and st != "-"}
    affected = sum(isolates_of[st] for st in genuine)

    # The corrected figures the review states.
    assert f"{len(genuine)} of {len(lineages_of) - 1:,}" in flat
    assert f"{affected:,} ({affected / len(rows):.1%})" in flat
    assert str(max(len(ls) for ls in genuine.values())) in flat

    # And the claim that the reported maximum is the untyped group.
    assert f"{untyped_span} lineages" in flat
    assert untyped_span > max(len(ls) for ls in genuine.values()), (
        "the untyped group no longer spans more lineages than any real ST, "
        "so the review's central C4 finding needs rechecking")

    # The verdict must not be overturned by the correction.
    assert "verdict stands" in flat.lower()


def test_containment_excludes_untyped_from_the_inner_groups():
    """The defect this guards against: MLST's "-" counted as a sequence type.

    Untyped isolates are unrelated to each other, so they scatter across
    lineages and are guaranteed to look like the worst "split ST" in the
    cohort. The outer denominator must NOT shrink, because every lineage
    exists whether or not it holds a typed isolate.
    """
    validate = load_module("15_lineage_validate.py")
    import pandas as pd

    # ST1 sits in one lineage; ST2 is split across two; the three untyped
    # isolates scatter across three lineages and must not count as a split ST.
    st = pd.Series(["1", "1", "2", "2", "-", "-", "-"])
    lineage = pd.Series(["L1", "L1", "L1", "L2", "L1", "L2", "L3"])

    got = validate.containment(st, lineage)
    assert got["inner_groups"] == 2, "untyped counted as a sequence type"
    assert got["inner_split_across_outer"] == 1, "only ST2 is split"
    assert got["inner_dropped_isolates"] == 3
    # L3 holds nothing but untyped isolates and must still be counted.
    assert got["outer_groups"] == 3, "the lineage denominator shrank"
    # L1 holds ST1 and ST2, so exactly one lineage merges sequence types.
    assert got["outer_merging_inner"] == 1

    # Without the exclusion the old, wrong answers come back.
    old = validate.containment(st, lineage, drop_inner=())
    assert old["inner_groups"] == 3
    assert old["inner_split_across_outer"] == 2


def test_the_handoff_carries_the_corrected_c4_figures():
    """Pins C4's figures to the assignments table so they cannot drift back."""
    import collections
    import csv

    flat = " ".join((PROJECT_ROOT / "docs" / "03_m5_to_m6_handoff.md")
                    .read_text(encoding="utf-8").split())
    with (PROJECT_ROOT / "data" / "processed"
          / "lineage_assignments_full.csv").open(encoding="utf-8") as handle:
        rows = list(csv.DictReader(handle))

    lineages_of = collections.defaultdict(set)
    isolates_of = collections.Counter()
    sts_of = collections.defaultdict(set)
    for row in rows:
        if row["sequence_type"] not in ("-", "nan", ""):
            lineages_of[row["sequence_type"]].add(row["lineage"])
            isolates_of[row["sequence_type"]] += 1
            sts_of[row["lineage"]].add(row["sequence_type"])

    split = {k: v for k, v in lineages_of.items() if len(v) > 1}
    affected = sum(isolates_of[k] for k in split)
    merging = sum(1 for v in sts_of.values() if len(v) > 1)
    all_lineages = len({r["lineage"] for r in rows})

    assert f"{len(split)} of {len(lineages_of):,}" in flat
    assert f"{affected:,} of 8,144 isolates ({affected / len(rows):.1%})" in flat
    assert f"at most **{max(len(v) for v in split.values())}**" in flat
    assert f"{merging} of {all_lineages} lineages merge" in flat
    # The superseded figures must survive only inside the correction notice.
    assert "were corrected" in flat
    assert "45 lineages that was the untyped" in flat


def test_the_m6_protocol_pins_the_lineage_definition_it_claims():
    """M7 is told to assert this digest before splitting, as a hard stop. If the
    protocol quotes a digest that does not match the file, that stop fires on
    the wrong thing -- or worse, a later regeneration silently makes the
    protocol point at assignments nobody reviewed."""
    import hashlib

    protocol = PROJECT_ROOT / "docs" / "05_m6_protocol.md"
    assert protocol.exists(), "the M6 protocol is missing"
    text = protocol.read_text(encoding="utf-8")
    flat = " ".join(text.split())

    assignments = PROJECT_ROOT / "data" / "processed" / "lineage_assignments_full.csv"
    digest = hashlib.sha256(assignments.read_bytes()).hexdigest()
    assert digest in text, (
        "the protocol's pinned digest does not match "
        "lineage_assignments_full.csv")

    # The QC assessment rests on every failure being a contig-threshold
    # failure. If that stops being true the sensitivity analysis in section 3
    # is describing the wrong exclusions.
    import pandas as pd
    qc = pd.read_csv(PROJECT_ROOT / "data" / "interim" / "assembly_qc_full.csv")
    failures = qc.loc[~qc["qc_pass"], "qc_fail_reasons"].value_counts()
    assert set(failures.index) <= {"contigs>500", "contigs>500;contig_n50<20000"}, (
        "a QC failure mode appeared that the protocol does not describe")
    assert f"{int(failures.get('contigs>500', 0))} on `contigs>500` alone" in flat

    # It must not claim M6 has started, and must keep the preregistration rule.
    assert "Nothing in M6 has been run" in flat
    assert "Nothing moves from exploratory to confirmatory" in flat
    # The registered C6 verdict must not be rewritten by the interpretation rule.
    assert "registered verdict is not restated or revised" in flat.lower()
    # And the independent-validation limit must be stated, not implied.
    assert "must not be reported as confirmation" in flat


def test_the_ab_mechanics_rest_on_facts_that_still_hold():
    """Section 5.1 justifies k=5 over k=10 and AUROC over AUPRC from properties
    of this cohort, not from preference. If those properties change the
    justification has to be rewritten, so they are asserted here."""
    import pandas as pd

    flat = " ".join((PROJECT_ROOT / "docs" / "05_m6_protocol.md")
                    .read_text(encoding="utf-8").split())
    assignments = pd.read_csv(
        PROJECT_ROOT / "data" / "processed" / "lineage_assignments_full.csv",
        dtype=str)

    sizes = assignments["lineage"].value_counts()
    n = len(assignments)
    assert str(sizes.iloc[0]) in flat, "the largest-lineage figure moved"
    # k=10 would put one lineage at ~0.9 of a fold; k=5 halves that.
    assert round(sizes.iloc[0] / (n / 10), 2) == 0.90
    assert round(sizes.iloc[0] / (n / 5), 2) == 0.45

    # The phenotype-pure count is cited only as the claim that was CORRECTED,
    # so it must still appear, but AUROC's justification no longer rests on it.
    pure = int((assignments.groupby("lineage")["phenotype"].nunique() == 1).sum())
    assert f"{pure} of {len(sizes)} phenotype-pure" in flat
    assert "prevalence-invariant" in flat

    # A result that looks good must already be declared a failure.
    assert "Δ ≤ 0" in flat or "not** a favourable result" in flat
    assert "leak-injection test" in flat


def test_q_b_states_a_confound_that_is_real():
    """Q-B says mode and tool version are perfectly collinear, so the test
    cannot attribute a difference to mode. If a crossover ever appears the
    stated limit is wrong and the question could be sharpened."""
    import pandas as pd

    flat = " ".join((PROJECT_ROOT / "docs" / "05_m6_protocol.md")
                    .read_text(encoding="utf-8").split())
    portal = pd.read_csv(
        PROJECT_ROOT / "data" / "interim" / "portal_genotype_full.csv",
        dtype=str)

    pairs = portal.groupby("annotation_tool_mode")["annotation_tool_version"] \
                  .nunique()
    assert (pairs == 1).all(), (
        "a mode now spans more than one tool version; the protocol's "
        "collinearity claim no longer holds")
    counts = portal["annotation_tool_mode"].value_counts()
    assert f"{counts['Fast']:,} Fast rows" in flat
    assert f"{counts['Full']:,} Full rows" in flat

    # The demotion must stay disclosed rather than quietly applied.
    assert "demoted to exploratory" in flat
    assert "2026-12-14" in flat
    assert "nobody can call a test of it blind" in flat


def test_the_feature_count_definition_reproduces_the_pilot_prior():
    """Q-A's prior is the pilot's median 8.0 and rho -0.178. Those pin the
    definition: only one way of counting reproduces them, and if the full-cohort
    count were taken another way the comparison to the prior would be empty."""
    import pandas as pd
    from scipy.stats import spearmanr

    long_path = PROJECT_ROOT / "data" / "interim" / "amrfinder_hits_long_pilot.csv"
    if not long_path.exists():
        import pytest
        pytest.skip("pilot long table not present")

    long = pd.read_csv(long_path, dtype=str)
    qc = pd.read_csv(PROJECT_ROOT / "data" / "interim" / "assembly_qc_pilot.csv")

    amr = long[long["element_type"] == "AMR"]          # both AMR and POINT subtypes
    counts = amr.groupby("assembly_id")["element_symbol"].nunique()
    contigs = qc.set_index("assembly_id")["number_of_contigs"].reindex(counts.index)
    rho, _ = spearmanr(counts.values, contigs.values)

    assert counts.median() == 8.0, "the counted quantity no longer gives 8.0"
    assert round(rho, 3) == -0.178, f"rho is {rho:.3f}, not the recorded -0.178"

    # The narrower definition must NOT reproduce it, or the pin is not a pin.
    narrow = long[(long["element_type"] == "AMR")
                  & (long["element_subtype"] == "AMR")]
    n_counts = narrow.groupby("assembly_id")["element_symbol"].nunique()
    assert n_counts.median() != 8.0

    flat = " ".join((PROJECT_ROOT / "docs" / "05_m6_protocol.md")
                    .read_text(encoding="utf-8").split())
    assert "both** the `AMR` and `POINT` subtypes" in flat
    assert "before** the `min_isolate_count: 2`" in flat


def test_the_measured_fold_constraints_still_hold():
    """Section 5.1 chooses k=5 from measured prevalence spread and warns that
    folds are not exchangeable because lineage counts vary 15-fold. Both come
    from running the real splitter, so both are re-run here."""
    import pandas as pd
    from sklearn.model_selection import StratifiedGroupKFold

    assignments = pd.read_csv(
        PROJECT_ROOT / "data" / "processed" / "lineage_assignments_full.csv",
        dtype=str)
    y = (assignments["phenotype"] == "resistant").astype(int).values
    groups = assignments["lineage"].values

    measured = {}
    for k in (5, 10):
        prevalence, per_fold_groups = [], []
        for seed in range(10):
            cv = StratifiedGroupKFold(n_splits=k, shuffle=True, random_state=seed)
            for train, test in cv.split(assignments, y, groups=groups):
                assert not (set(groups[train]) & set(groups[test])), (
                    "a lineage appeared on both sides of a grouped split")
                prevalence.append(y[test].mean())
                per_fold_groups.append(len(set(groups[test])))
        measured[k] = (max(prevalence) - min(prevalence),
                       min(per_fold_groups), max(per_fold_groups))

    spread_5, lo_5, hi_5 = measured[5]
    spread_10 = measured[10][0]
    # k=5 must still be the tighter choice, which is why it is chosen.
    assert spread_5 < spread_10 / 3, (
        "k=5 is no longer clearly tighter than k=10; the choice needs redoing")
    assert round(spread_5, 3) == 0.027
    assert (lo_5, hi_5) == (12, 175)

    flat = " ".join((PROJECT_ROOT / "docs" / "05_m6_protocol.md")
                    .read_text(encoding="utf-8").split())
    assert "12 – 175" in flat and "0.027" in flat
    assert "not** exchangeable across folds" in flat
    # The correction must stay visible.
    assert "does not support that at k = 5" in flat


def test_the_annotation_population_reconciles():
    """M6 annotates 8,170. The protocol's table must match the QC table, since
    a stop condition is defined against it."""
    import pandas as pd

    qc = pd.read_csv(PROJECT_ROOT / "data" / "interim" / "assembly_qc_full.csv")
    assignments = pd.read_csv(
        PROJECT_ROOT / "data" / "processed" / "lineage_assignments_full.csv",
        dtype=str)

    verified = qc["verification"] == "ok"
    assert len(qc) == 8172
    assert int((~verified).sum()) == 2
    assert bool(qc.loc[~verified, "qc_pass"].all()), (
        "an identity failure is no longer QC-passing; the protocol says both were")
    assert int(verified.sum()) == 8170
    assert int((verified & qc["qc_pass"]).sum()) == len(assignments) == 8144

    flat = " ".join((PROJECT_ROOT / "docs" / "05_m6_protocol.md")
                    .read_text(encoding="utf-8").split())
    assert "8,144 gated + 26 QC-failing" in flat
    assert "exactly 8,170 distinct `assembly_id`" in flat


def test_the_auroc_undefined_rule_is_specified_and_its_premise_holds():
    """AUROC does not exist for a single-class fold. The protocol says this
    cannot arise in the specified configuration and gives a rule anyway; both
    halves are checked, because a safeguard whose premise has silently changed
    is worse than no safeguard."""
    import pandas as pd
    from sklearn.model_selection import StratifiedGroupKFold

    flat = " ".join((PROJECT_ROOT / "docs" / "05_m6_protocol.md")
                    .read_text(encoding="utf-8").split())
    assignments = pd.read_csv(
        PROJECT_ROOT / "data" / "processed" / "lineage_assignments_full.csv",
        dtype=str)
    y = (assignments["phenotype"] == "resistant").astype(int).values
    groups = assignments["lineage"].values

    minority, single_class = [], 0
    for seed in range(10):
        cv = StratifiedGroupKFold(n_splits=5, shuffle=True, random_state=seed)
        for _, test in cv.split(assignments, y, groups=groups):
            pos, neg = int(y[test].sum()), int((1 - y[test]).sum())
            minority.append(min(pos, neg))
            if pos == 0 or neg == 0:
                single_class += 1

    assert single_class == 0, (
        "a single-class fold now occurs; the protocol says it does not")
    assert f"{min(minority):,} to {max(minority):,}" in flat, (
        "the minority-class range in the protocol no longer matches")

    # The pure lineages are too small to fill a fold; that is why.
    pure = assignments.groupby("lineage")["phenotype"].nunique() == 1
    pure_isolates = int(assignments["lineage"].isin(
        pure[pure].index).sum())
    assert f"{pure_isolates} isolates between them" in flat

    # The rule itself.
    assert "never silently dropped" in flat
    assert "has no counterpart under regime A" in flat
    assert "declared unusable at that configuration" in flat
    assert "not** by quietly raising or lowering k" in flat


def test_the_confirmatory_classification_is_internally_consistent():
    """Every governed analysis must be classified exactly once, the count must
    match what the section header claims, and E-1 must not be confusable with
    Q-B -- they concern the same field and different questions."""
    import re

    text = (PROJECT_ROOT / "docs" / "05_m6_protocol.md").read_text(encoding="utf-8")
    rows = re.findall(r"^\| (?:5\.\d|—|\d) \| (.+?) \| (.+?) \|$", text, re.M)
    confirmatory = [r for r in rows if "**confirmatory**" in r[1]]
    exploratory = [r for r in rows if r[1].startswith("exploratory")]

    assert len(confirmatory) == 4, "the inventory no longer holds four"
    assert "Three sections, four analyses" in " ".join(text.split())
    assert len({r[0] for r in rows}) == len(rows), "an analysis is listed twice"

    flat = " ".join(text.split())
    # E-1 must be in the exploratory inventory, not merely declared demoted.
    assert any("E-1" in r[0] for r in exploratory), (
        "E-1 is called exploratory but is not in the exploratory list")
    assert "E-1 is not Q-B" in flat
    assert "Q-B is confirmatory; E-1 is not" in flat
    # And the demotion's reason must remain on the document's face.
    assert "demoted to exploratory" in flat
