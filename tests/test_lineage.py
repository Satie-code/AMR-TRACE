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
    assert set(cfg["gate"]["pilot_must_pass"]) <= set(criteria)
    for name, body in criteria.items():
        assert body.get("question", "").strip(), f"{name} has no question"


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
def test_clustering_is_deterministic():
    clusterer = load_module("14_lineage_cluster.py")
    rng = np.random.default_rng(0)
    points = rng.random((40, 3))
    matrix = np.abs(points[:, None, :] - points[None, :, :]).sum(axis=2)
    np.fill_diagonal(matrix, 0.0)
    first = clusterer.cluster_at(matrix, "average", 0.5)
    again = clusterer.cluster_at(matrix, "average", 0.5)
    assert np.array_equal(first, again)


def test_a_finer_threshold_never_gives_fewer_clusters():
    """Monotonicity. A sweep that violated this would mean the clustering is
    not a hierarchy cut and the sensitivity table could not be read as one."""
    clusterer = load_module("14_lineage_cluster.py")
    rng = np.random.default_rng(1)
    points = rng.random((50, 2))
    matrix = np.abs(points[:, None, :] - points[None, :, :]).sum(axis=2)
    np.fill_diagonal(matrix, 0.0)
    counts = [
        len(set(clusterer.cluster_at(matrix, "average", t)))
        for t in (0.05, 0.1, 0.2, 0.4, 0.8)
    ]
    assert counts == sorted(counts, reverse=True), counts


def test_distance_matrix_is_symmetric_with_zero_diagonal():
    clusterer = load_module("14_lineage_cluster.py")
    pairs = pd.DataFrame({
        "reference": ["a", "a", "b"],
        "query": ["b", "c", "c"],
        "distance": [0.1, 0.2, 0.3],
    })
    matrix = clusterer.distance_matrix(pairs, ["a", "b", "c"])
    assert np.allclose(matrix, matrix.T)
    assert np.allclose(np.diag(matrix), 0.0)
    assert matrix[0, 1] == 0.1 and matrix[1, 0] == 0.1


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
    matrix = pd.read_csv(PROJECT_ROOT / amr_cfg["outputs"]["feature_matrix"])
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
