"""
AMR-TRACE | shared I/O for the lineage pipeline

Reads mash's lower-triangular distance output into scipy's condensed form, and
walks pairs a row at a time so that nothing ever holds all of them at once.

Why a triangle rather than `mash dist`
--------------------------------------
`mash dist` of a sketch against itself writes one line per ORDERED pair, and
each line repeats both absolute paths. On the 95-genome pilot that is 1.5 MB
and nobody notices. On the 8,172-genome cohort it is 66,781,584 lines at about
165 bytes each: roughly 11 GB of text to describe 0.27 GB of numbers, and a
pandas read of it would need several GB of RAM.

`mash triangle` writes the lower triangle in PHYLIP form -- each genome's name
once, followed by its distances to the genomes above it -- which is 382 MB for
the same information. It was verified to be bit-identical to `mash dist` on the
pilot (maximum absolute difference exactly 0.0), so this is a change of
encoding only, not of method, and the pilot's published numbers still stand.

Pair enumeration
----------------
The C1 leakage test compares pair distances between groups, so it needs every
pair's distance alongside both members' labels. Enumerating 33,386,706 pairs
with itertools.combinations and collecting them into a DataFrame -- which is
what the pilot did -- would be a 2.4 GB table. `iter_pair_blocks` instead
yields one row of the triangle at a time, already vectorised, so peak memory is
one row rather than the whole set.
"""

from __future__ import annotations

from pathlib import Path
from typing import Iterator

import numpy as np


def condensed_index(n: int, i: int, j: int) -> int:
    """Position of pair (i, j), i < j, in scipy's condensed distance vector."""
    if i > j:
        i, j = j, i
    return n * i - i * (i + 1) // 2 + (j - i - 1)


def read_triangle(path: Path) -> tuple[list[str], np.ndarray]:
    """Read a `mash triangle` file into (names, condensed distances).

    The returned vector is exactly what scipy.cluster.hierarchy.linkage wants,
    so no square matrix is ever built. mash writes a LOWER triangle (row i
    holds the distances to rows 0..i-1) while scipy's condensed form is indexed
    by (min, max), hence the index arithmetic rather than a plain copy.
    """
    with Path(path).open(encoding="utf-8") as handle:
        header = handle.readline().strip()
        if not header:
            raise ValueError(f"{path} is empty")
        try:
            declared = int(header)
        except ValueError as exc:
            raise ValueError(
                f"{path} does not start with a genome count; mash triangle "
                f"writes one. First line was {header!r}"
            ) from exc

        names: list[str] = []
        condensed = np.zeros(declared * (declared - 1) // 2, dtype=np.float64)
        seen = 0
        for line in handle:
            line = line.rstrip("\n")
            if not line:
                continue
            parts = line.split("\t")
            index = len(names)
            names.append(_accession(parts[0]))
            values = parts[1:]
            if len(values) != index:
                raise ValueError(
                    f"{path}: row {index} carries {len(values)} distances, "
                    f"expected {index}. The triangle is malformed."
                )
            if index:
                row = np.asarray(values, dtype=np.float64)
                left = np.arange(index)
                positions = (
                    declared * left - left * (left + 1) // 2 + (index - left - 1)
                )
                condensed[positions] = row
            seen += 1

    if seen != declared:
        raise ValueError(
            f"{path}: header declares {declared} genomes but the file holds "
            f"{seen} rows. A truncated distance file would silently change "
            f"every cluster, so this is refused rather than padded."
        )
    return names, condensed


def _accession(field: str) -> str:
    """Strip mash's path and suffix, leaving the assembly accession."""
    stem = field.strip().split("/")[-1]
    for suffix in (".fna.gz", ".fna", ".fa.gz", ".fa", ".fasta.gz", ".fasta"):
        if stem.endswith(suffix):
            return stem[: -len(suffix)]
    return stem


def iter_pair_blocks(
    condensed: np.ndarray, n: int
) -> Iterator[tuple[int, np.ndarray, np.ndarray]]:
    """Yield (i, partners, distances) for each i, with partners all j > i.

    Walks the condensed vector in order, so each block is a contiguous slice
    and no index arrays for the whole pair set are ever allocated. Together the
    blocks cover every unordered pair exactly once.
    """
    expected = n * (n - 1) // 2
    if condensed.shape[0] != expected:
        raise ValueError(
            f"condensed vector holds {condensed.shape[0]} values, but "
            f"{n} genomes imply {expected}"
        )
    start = 0
    for i in range(n - 1):
        width = n - i - 1
        yield i, np.arange(i + 1, n), condensed[start : start + width]
        start += width


def pair_group_distances(
    condensed: np.ndarray,
    n: int,
    member: np.ndarray,
    restrict_same: np.ndarray | None = None,
) -> tuple[np.ndarray, np.ndarray]:
    """Split pair distances by whether BOTH members satisfy `member`.

    `member` is a boolean per isolate -- here, carries an acquired
    tetracycline determinant. `restrict_same`, when given, is an integer code
    per isolate and only pairs sharing a code are considered, which is how the
    within-sequence-type comparison holds ancestry approximately constant.

    Returns (distances where both are members, distances where not both are).
    Note the asymmetry: "sharing" means BOTH carry a determinant, so a pair of
    one carrier and one non-carrier counts as not sharing. That is the right
    reading for the question asked -- whether carrying the same determinant
    draws two genomes together -- but it means the two groups are not a
    carrier/non-carrier split and should not be described as one.
    """
    member = np.asarray(member, dtype=bool)
    sharing: list[np.ndarray] = []
    apart: list[np.ndarray] = []
    for i, partners, distances in iter_pair_blocks(condensed, n):
        if restrict_same is not None:
            mask = restrict_same[partners] == restrict_same[i]
            if not mask.any():
                continue
            partners, distances = partners[mask], distances[mask]
        both = member[i] & member[partners]
        if both.any():
            sharing.append(distances[both])
        other = ~both
        if other.any():
            apart.append(distances[other])
    empty = np.empty(0, dtype=np.float64)
    return (
        np.concatenate(sharing) if sharing else empty,
        np.concatenate(apart) if apart else empty,
    )


def reorder_condensed(
    condensed: np.ndarray, from_names: list[str], to_names: list[str]
) -> np.ndarray:
    """Re-express a condensed distance vector in a different genome order.

    mash sketches in the order of the list it was given, so its triangle
    normally already matches the manifest. "Normally" is not good enough here:
    if the orders ever diverged, every pair would be silently mispaired and the
    clusters would be wrong in a way no downstream check would catch. So the
    reindex is done explicitly rather than assumed.

    Works a row at a time through the index arithmetic, so no square matrix is
    built -- that would be 0.53 GB at full-cohort scale for a pure relabelling.
    """
    if from_names == to_names:
        return condensed
    missing = set(to_names) - set(from_names)
    if missing:
        raise ValueError(
            f"{len(missing)} genome(s) absent from the distance file, e.g. "
            f"{sorted(missing)[:5]}"
        )
    source = len(from_names)
    position = {name: i for i, name in enumerate(from_names)}
    mapped = np.array([position[name] for name in to_names], dtype=np.int64)

    size = len(to_names)
    out = np.zeros(size * (size - 1) // 2, dtype=condensed.dtype)
    start = 0
    for i in range(size - 1):
        width = size - i - 1
        a = mapped[i]
        b = mapped[i + 1 :]
        low = np.minimum(a, b)
        high = np.maximum(a, b)
        out[start : start + width] = condensed[
            source * low - low * (low + 1) // 2 + (high - low - 1)
        ]
        start += width
    return out


def registered_criteria(cfg: dict) -> dict:
    """The REGISTERED C2 thresholds, which govern at every scale.

    Fixed before any clustering was run and never varied by manifest. This is
    the criterion the gate uses and the one the operating point is selected
    under, so that no later addition can displace it.
    """
    return dict(cfg["criteria"]["C2_structure"]["thresholds"])


def supplementary_criteria(cfg: dict) -> dict | None:
    """The SUPPLEMENTARY structural thresholds, or None if absent.

    Not a registered criterion and not preregistered: added after the pilot
    was validated and before the full cohort was clustered. Reported alongside
    the registered result, never merged with it and never used in its place.
    """
    block = cfg["criteria"].get("C2_S_structure_supplementary")
    if not block:
        return None
    return dict(block["thresholds"])



def subset_condensed(condensed: np.ndarray, n: int,
                     keep: "list[int] | np.ndarray") -> np.ndarray:
    """The condensed distances among `keep` only, in the order given.

    Row-wise rather than via squareform or triu_indices: on the full cohort
    either of those allocates hundreds of megabytes to restate what the
    condensed vector already holds.

    For i < j the condensed index is n*i - i*(i+1)//2 + (j - i - 1), so one
    row's distances to all later members are a single fancy-index slice.
    """
    keep = np.asarray(keep, dtype=np.int64)
    if keep.size and (keep.min() < 0 or keep.max() >= n):
        raise ValueError("keep holds an index outside the matrix")
    if np.any(np.diff(keep) <= 0):
        raise ValueError(
            "keep must be strictly increasing: the condensed layout is defined "
            "for i < j, and an unsorted subset would silently read the wrong "
            "cells rather than fail"
        )
    m = keep.size
    out = np.empty(m * (m - 1) // 2, dtype=condensed.dtype)
    pos = 0
    for offset, i in enumerate(keep[:-1]):
        others = keep[offset + 1:]
        base = n * i - i * (i + 1) // 2 - i - 1
        count = others.size
        out[pos:pos + count] = condensed[base + others]
        pos += count
    return out


def odds_ratio_ci(table, confidence: float = 0.95) -> dict:
    """Sample odds ratio, its confidence interval, Fisher's exact p, and sizes.

    The sample estimator is used on purpose: it is what fisher_exact reports,
    so the registered C6 number is unchanged and the interval is added beside
    it rather than replacing it with a different estimator's point estimate.
    """
    from scipy.stats import fisher_exact
    from scipy.stats.contingency import odds_ratio as _odds_ratio

    rows = [[int(table[0][0]), int(table[0][1])],
            [int(table[1][0]), int(table[1][1])]]
    n_total = sum(sum(r) for r in rows)
    sample_or, p_value = fisher_exact(rows)
    result = {
        "table": rows,
        "n": n_total,
        "odds_ratio": float(sample_or),
        "p_value": float(p_value),
        "ci_low": None,
        "ci_high": None,
        "ci_note": None,
    }
    # A zero cell makes the sample odds ratio 0 or infinite and the interval
    # one-sided; say so rather than printing an interval that looks finite.
    if min(rows[0] + rows[1]) == 0:
        result["ci_note"] = (
            "a zero cell: the sample odds ratio is unbounded on one side and no "
            "finite interval is reported"
        )
        return result
    try:
        interval = _odds_ratio(rows, kind="sample").confidence_interval(confidence)
        result["ci_low"] = float(interval.low)
        result["ci_high"] = float(interval.high)
    except Exception as error:                        # pragma: no cover
        result["ci_note"] = f"interval unavailable: {error}"
    return result


def mantel_haenszel(tables: "list[list[list[int]]]") -> dict:
    """Mantel-Haenszel odds ratio across strata, with a RBG interval and test.

    Used to ask whether the C6 association survives conditioning on population
    structure: a rare sequence type supplies singletons for reasons that have
    nothing to do with assembly quality, so the unstratified association can be
    structural rather than technical.

    Implemented here because statsmodels is not among this project's pinned
    packages. Strata with no variation contribute nothing to either sum, which
    is the intended behaviour, not a silent drop.
    """
    import math

    r_sum = s_sum = 0.0
    a_sum = e_sum = v_sum = 0.0
    # Robins-Breslow-Greenland accumulators
    rbg_1 = rbg_2 = rbg_3 = 0.0
    used = 0
    for table in tables:
        a, b = float(table[0][0]), float(table[0][1])
        c, d = float(table[1][0]), float(table[1][1])
        n = a + b + c + d
        if n <= 1:
            continue
        used += 1
        r = a * d / n
        s = b * c / n
        r_sum += r
        s_sum += s
        a_sum += a
        e_sum += (a + b) * (a + c) / n
        v_sum += ((a + b) * (c + d) * (a + c) * (b + d)) / (n * n * (n - 1))
        rbg_1 += (a + d) * r / n
        rbg_2 += ((a + d) * s + (b + c) * r) / n
        rbg_3 += (b + c) * s / n

    out = {
        "n_strata_used": used,
        "odds_ratio": None,
        "ci_low": None,
        "ci_high": None,
        "p_value": None,
        "note": None,
    }
    if r_sum == 0 or s_sum == 0:
        out["note"] = (
            "no stratum carries both a discordant pair and a concordant one, so "
            "a stratified odds ratio is not estimable"
        )
        return out
    or_mh = r_sum / s_sum
    out["odds_ratio"] = float(or_mh)
    var_log = (rbg_1 / (2 * r_sum ** 2)
               + rbg_2 / (2 * r_sum * s_sum)
               + rbg_3 / (2 * s_sum ** 2))
    if var_log > 0:
        se = math.sqrt(var_log)
        out["ci_low"] = float(math.exp(math.log(or_mh) - 1.96 * se))
        out["ci_high"] = float(math.exp(math.log(or_mh) + 1.96 * se))
    if v_sum > 0:
        from scipy.stats import chi2
        chi_square = (abs(a_sum - e_sum) - 0.5) ** 2 / v_sum
        out["p_value"] = float(chi2.sf(chi_square, 1))
        out["chi_square"] = float(chi_square)
    return out


def structural_criteria(cfg: dict, manifest: str) -> tuple[dict, bool]:
    """Kept for callers that want one threshold set: always the registered one.

    An earlier version returned the supplementary set for non-pilot manifests,
    which would have let a supplementary assessment choose the operating point
    and so override the registered criterion indirectly. It no longer varies.
    """
    return registered_criteria(cfg), False


def satisfies_structure(shape: dict, limits: dict) -> bool:
    """Check a cluster-size shape against whichever threshold set applies.

    Each key is applied only if present, so the pilot's count-based rule and
    the cohort's fraction-based one both work without a second code path.
    """
    if "max_largest_cluster_fraction" in limits:
        if shape["largest_fraction"] > limits["max_largest_cluster_fraction"]:
            return False
    if "min_clusters_with_at_least_5" in limits:
        if shape["clusters_ge_5"] < limits["min_clusters_with_at_least_5"]:
            return False
    if "min_fraction_in_clusters_of_5_plus" in limits:
        if shape["fraction_in_clusters_of_5_plus"] < limits[
                "min_fraction_in_clusters_of_5_plus"]:
            return False
    if "max_singleton_fraction" in limits:
        if shape["singleton_fraction"] > limits["max_singleton_fraction"]:
            return False
    return True


def describe_shape(sizes, total: int) -> dict:
    """Cluster-size summary, including the fractions the scale-free rule needs."""
    return {
        "n_clusters": int(len(sizes)),
        "largest": int(sizes.iloc[0]),
        "largest_fraction": float(sizes.iloc[0] / total),
        "singletons": int((sizes == 1).sum()),
        "singleton_fraction": float((sizes == 1).sum() / total),
        "clusters_ge_5": int((sizes >= 5).sum()),
        "fraction_in_clusters_of_5_plus": float(
            sizes[sizes >= 5].sum() / total),
        "median_size": float(sizes.median()),
    }


def resolve_population(
    manifest_path: Path, qc_path: Path, exclude_failures: bool = True,
    verification_path: Path | None = None,
) -> tuple["pd.DataFrame", dict]:
    """The isolates to cluster, in manifest order, with why any were dropped.

    Returns (table, attrition). The table carries assembly_id, phenotype,
    source_database and n_contigs -- everything the lineage scripts need about
    an isolate that is not a distance or a sequence type.

    Manifest order is preserved deliberately. scipy's fcluster numbers clusters
    by first appearance in the input, so clustering the same isolates in a
    different order yields the same partition under permuted labels, and
    L001 would stop meaning what it meant in an earlier run.

    The attrition dict is returned rather than printed so the caller can put it
    in an audit: a population that quietly shrank is the kind of thing that
    makes a later comparison meaningless.

    If `verification_path` is given, accessions whose verification is not 'ok'
    are dropped BEFORE QC is consulted, and counted separately. The cohort is
    the verified cohort: an accession that no longer matches the biosample or
    the organism recorded for it is not a member, and an organism mismatch may
    not be E. coli at all -- which in a mash distance matrix does not merely
    add a row, it can move a cluster boundary.
    """
    import pandas as pd

    manifest = pd.read_csv(manifest_path, sep="\t", dtype=str)
    qc = pd.read_csv(qc_path).set_index("assembly_id")

    ordered = list(manifest["assembly_id"])

    unverified: list[str] = []
    verification_reasons: dict[str, int] = {}
    if verification_path is not None and Path(verification_path).exists():
        ver = pd.read_csv(verification_path, dtype=str)
        column = "verification" if "verification" in ver.columns else None
        if column is None:
            raise ValueError(
                f"{verification_path} has no 'verification' column; refusing to "
                "guess which column carries the verdict, because picking the "
                "wrong one would silently change the population"
            )
        verdict = dict(zip(ver["assembly_id"], ver[column].astype(str).str.lower()))
        unverified = [a for a in ordered if verdict.get(a, "missing") != "ok"]
        for a in unverified:
            reason = verdict.get(a, "absent from the verification table")
            verification_reasons[reason] = verification_reasons.get(reason, 0) + 1
        dropped = set(unverified)
        ordered = [a for a in ordered if a not in dropped]

    not_in_qc = [a for a in ordered if a not in qc.index]
    present = [a for a in ordered if a in qc.index]
    if exclude_failures:
        kept = [a for a in present if bool(qc.at[a, "qc_pass"])]
    else:
        kept = present
    failed = [a for a in present if a not in set(kept)]

    table = pd.DataFrame({
        "assembly_id": kept,
        "phenotype": qc.loc[kept, "phenotype"].to_numpy(),
        "source_database": qc.loc[kept, "source_database"].to_numpy(),
        "n_contigs": qc.loc[kept, "number_of_contigs"].to_numpy(),
    })
    attrition = {
        "manifest": len(ordered) + len(unverified),
        "unverified": len(unverified),
        "unverified_reasons": verification_reasons,
        "unverified_examples": unverified[:5],
        "verified": len(ordered),
        "absent_from_qc": len(not_in_qc),
        "absent_examples": not_in_qc[:5],
        "qc_failures": len(failed),
        "evaluated": len(kept),
        "exclude_failures": bool(exclude_failures),
    }
    return table, attrition


def load_sibling_script(filename: str):
    """Import a digit-prefixed sibling script as a module.

    `import 11_rule_baseline` is not valid Python, but reimplementing another
    script's provenance gate is worse than loading it: two copies of a check
    are two things to drift apart.
    """
    import importlib.util

    path = Path(__file__).resolve().parent / filename
    spec = importlib.util.spec_from_file_location(
        "amrtrace_" + filename.replace(".py", ""), path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module
