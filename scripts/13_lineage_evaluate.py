"""
AMR-TRACE | M5: evaluate candidate lineage-clustering methods (criterion C1-C2)

Runs mash and mlst over a manifest, then tests the criterion that decides the
method: does the distance measure encode the phenotype?

WHY C1 HAS VETO POWER
---------------------
A lineage-aware split exists to measure generalisation to unseen population
structure. Mash distance is a whole-genome k-mer distance, so it counts
accessory content -- plasmids included. The tetracycline determinants this
project predicts are largely plasmid- and transposon-borne, so two isolates
that share a resistance plasmid can be pulled together BY THE RESISTANCE
ITSELF. Cluster on that and the "held-out lineage" partly encodes the held-out
label, which would make the M7 result meaningless in a way no downstream
check would catch.

THE CONTROL THAT MAKES THE TEST INFORMATIVE
-------------------------------------------
Resistant isolates really can be phylogenetically clustered -- that is the Yu
et al. 2025 effect this project is about -- so finding that tet-sharing pairs
are closer proves nothing on its own: it is exactly what true lineage
structure predicts. The informative comparison is WITHIN a sequence type.
Among pairs of the same ST, ancestry is held approximately constant, so any
remaining association between distance and shared tetracycline genes is
accessory content rather than shared descent. That is the leak.

Usage (PowerShell, from the project root):
    .venv\\Scripts\\python.exe scripts\\13_lineage_evaluate.py --manifest pilot
"""

from __future__ import annotations

import argparse
import json
import subprocess
import sys
import tempfile
from itertools import combinations
from pathlib import Path

import numpy as np
import pandas as pd
import yaml
from scipy import stats

PROJECT_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(PROJECT_ROOT / "scripts"))

from wsl_bridge import WslError, check_distribution, to_wsl_path  # noqa: E402

CONFIG_PATH = PROJECT_ROOT / "configs" / "lineage.yaml"
AMR_CONFIG = PROJECT_ROOT / "configs" / "amrfinder.yaml"
SKETCH_SCRIPT = PROJECT_ROOT / "scripts" / "wsl" / "13_lineage_sketch.sh"
GENOME_DIR = PROJECT_ROOT / "data" / "raw" / "genomes"

MANIFESTS = {
    "pilot": PROJECT_ROOT / "data" / "metadata" / "pilot_manifest.tsv",
    "full": PROJECT_ROOT / "data" / "metadata" / "assembly_manifest.tsv",
}


def run_sketch(
    accessions: list[str], out_dir: Path, sketch_size: int, kmer: int,
    env_prefix: str, threads: int, scheme: str,
) -> None:
    """Sketch, measure distances and type, in one crossing into WSL."""
    missing = [a for a in accessions if not (GENOME_DIR / f"{a}.fna.gz").exists()]
    if missing:
        raise SystemExit(
            f"ERROR: {len(missing)} genome file(s) are missing, e.g. {missing[:3]}.\n"
            "Run the M2 download first."
        )

    with tempfile.NamedTemporaryFile(
        "w", suffix=".tsv", delete=False, newline="\n", encoding="utf-8"
    ) as handle:
        for accession in accessions:
            handle.write(f"{accession}\t{to_wsl_path(GENOME_DIR / f'{accession}.fna.gz')}\n")
        list_path = Path(handle.name)

    try:
        command = [
            "wsl", "-e", "bash", to_wsl_path(SKETCH_SCRIPT),
            "--env-prefix", env_prefix,
            "--genome-list", to_wsl_path(list_path),
            "--out-dir", to_wsl_path(out_dir),
            "--sketch-size", str(sketch_size),
            "--kmer", str(kmer),
            "--threads", str(threads),
            "--scheme", scheme,
        ]
        result = subprocess.run(command, check=False)
        if result.returncode != 0:
            raise SystemExit(f"ERROR: the WSL sketch script exited {result.returncode}")
    finally:
        list_path.unlink(missing_ok=True)


def read_distances(path: Path, accessions: set[str]) -> pd.DataFrame:
    """Load mash dist output as an upper-triangle pair table."""
    table = pd.read_csv(
        path, sep="\t", header=None,
        names=["reference", "query", "distance", "p_value", "shared_hashes"],
        dtype={"reference": str, "query": str},
    )
    for column in ("reference", "query"):
        table[column] = (
            table[column].str.replace(r"\.fna\.gz$", "", regex=True).str.split("/").str[-1]
        )
    unknown = (set(table["reference"]) | set(table["query"])) - accessions
    if unknown:
        raise SystemExit(
            f"ERROR: mash reported genomes not in the manifest: {sorted(unknown)[:5]}"
        )
    # Each unordered pair appears twice plus the self-comparisons; keep one copy.
    table = table[table["reference"] < table["query"]].reset_index(drop=True)
    return table


def read_mlst(path: Path) -> pd.DataFrame:
    """Parse mlst's tab output: file, scheme, ST, then locus columns."""
    rows = []
    for line in path.read_text(encoding="utf-8").splitlines():
        if not line.strip():
            continue
        fields = line.split("\t")
        accession = fields[0].split("/")[-1].replace(".fna.gz", "")
        rows.append({
            "assembly_id": accession,
            "scheme": fields[1] if len(fields) > 1 else "",
            "sequence_type": fields[2] if len(fields) > 2 else "",
            "loci": ";".join(fields[3:]) if len(fields) > 3 else "",
        })
    return pd.DataFrame(rows)


def leakage_test(
    pairs: pd.DataFrame, label: str
) -> dict:
    """Mann-Whitney U comparing distances of sharing against non-sharing pairs."""
    sharing = pairs.loc[pairs["shares_target_gene"], "distance"].to_numpy()
    apart = pairs.loc[~pairs["shares_target_gene"], "distance"].to_numpy()
    if len(sharing) < 3 or len(apart) < 3:
        return {
            "label": label, "n_sharing": len(sharing), "n_apart": len(apart),
            "testable": False,
        }
    result = stats.mannwhitneyu(sharing, apart, alternative="two-sided")
    # Common-language effect size: P(a sharing pair is closer than a random
    # non-sharing pair). 0.5 means no association; it is the rank-biserial
    # statistic rescaled, and it is reported because a p-value over 4,465
    # pairs says almost nothing about magnitude.
    probability_closer = 1.0 - result.statistic / (len(sharing) * len(apart))
    return {
        "label": label,
        "n_sharing": int(len(sharing)),
        "n_apart": int(len(apart)),
        "testable": True,
        "median_sharing": float(np.median(sharing)),
        "median_apart": float(np.median(apart)),
        "u_statistic": float(result.statistic),
        "p_value": float(result.pvalue),
        "probability_sharing_pair_is_closer": float(probability_closer),
    }


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--manifest", choices=sorted(MANIFESTS), default="pilot")
    parser.add_argument("--sketch-size", type=int, default=10000)
    parser.add_argument("--kmer", type=int, default=21)
    parser.add_argument("--threads", type=int, default=4)
    # ecoli_achtman_4, not ecoli: see scripts/wsl/12_setup_lineage.sh. "ecoli"
    # is the Pasteur scheme, which typed 66 of 100 pilot genomes under labels
    # the literature does not use; Achtman typed 99 and returned ST131, ST11,
    # ST167, ST69 and ST1193 -- the recognised AMR-associated lineages.
    parser.add_argument("--scheme", default="ecoli_achtman_4")
    parser.add_argument("--reuse", action="store_true",
                        help="reuse existing sketch output instead of recomputing")
    args = parser.parse_args()

    with CONFIG_PATH.open(encoding="utf-8") as handle:
        cfg = yaml.safe_load(handle)
    with AMR_CONFIG.open(encoding="utf-8") as handle:
        amr_cfg = yaml.safe_load(handle)

    lock_path = PROJECT_ROOT / cfg["outputs"]["version_lock"]
    if not lock_path.exists():
        print(f"ERROR: {lock_path.name} is missing. Run scripts/12_setup_lineage.py.",
              file=sys.stderr)
        return 2
    lock = json.loads(lock_path.read_text(encoding="utf-8"))
    env_prefix = lock["environment"]["prefix"]

    # The baseline is evaluated on the matrix's isolates, so lineages must be
    # defined on the same population or the M7 split will not line up with it.
    matrix = pd.read_csv(PROJECT_ROOT / amr_cfg["outputs"]["feature_matrix"])
    accessions = matrix["assembly_id"].tolist()
    truth = matrix.set_index("assembly_id")["phenotype"]

    out_dir = PROJECT_ROOT / "data" / "interim" / "lineage" / f"sketch_{args.manifest}"
    out_dir.mkdir(parents=True, exist_ok=True)

    print("AMR-TRACE | M5 method evaluation")
    print("=" * 72)
    print(f"Manifest   : {args.manifest} ({len(accessions)} isolates)")
    print(f"mash       : {lock['tools']['mash']['observed']}  "
          f"(s={args.sketch_size}, k={args.kmer})")
    print(f"mlst       : {lock['tools']['mlst']['observed']}  scheme={args.scheme}")

    distances_path = out_dir / "mash_distances.tsv"
    if args.reuse and distances_path.exists():
        print("\nReusing existing sketch output (--reuse)")
    else:
        try:
            check_distribution()
        except WslError as error:
            print(f"ERROR: {error}", file=sys.stderr)
            return 2
        print()
        run_sketch(accessions, out_dir, args.sketch_size, args.kmer,
                   env_prefix, args.threads, args.scheme)

    pairs = read_distances(distances_path, set(accessions))
    mlst = read_mlst(out_dir / "mlst.tsv").set_index("assembly_id")
    print(f"\nPairs      : {len(pairs):,} unordered")
    print(f"Distances  : min {pairs['distance'].min():.6f}, "
          f"median {pairs['distance'].median():.6f}, "
          f"max {pairs['distance'].max():.6f}")

    typed = mlst["sequence_type"].reindex(accessions)
    resolved = typed[~typed.isin(["", "-"]) & typed.notna()]
    print(f"MLST       : {len(resolved)}/{len(accessions)} typed, "
          f"{resolved.nunique()} distinct ST(s)")
    print(f"             most common: "
          f"{', '.join(f'ST{s} x{n}' for s, n in resolved.value_counts().head(5).items())}")

    # ---- which isolates carry a target-subclass determinant ----------------
    hits = pd.read_csv(PROJECT_ROOT / amr_cfg["outputs"]["features_long"])
    subclass = str(amr_cfg["features"]["tetracycline_subclass"]).upper()
    carriers = set(
        hits[
            (hits["element_type"] == "AMR")
            & (hits["element_subtype"] == "AMR")
            & (hits["drug_subclass"].astype(str).str.upper() == subclass)
            & (hits["assembly_id"].isin(accessions))
        ]["assembly_id"]
    )
    print(f"Carriers   : {len(carriers)}/{len(accessions)} carry a {subclass} determinant")

    pairs["shares_target_gene"] = (
        pairs["reference"].isin(carriers) & pairs["query"].isin(carriers)
    )
    pairs["same_st"] = (
        pairs["reference"].map(typed).eq(pairs["query"].map(typed))
        & pairs["reference"].map(typed).isin(resolved.unique())
    )
    pairs["same_phenotype"] = pairs["reference"].map(truth).eq(pairs["query"].map(truth))

    # ---- C1 ---------------------------------------------------------------
    overall = leakage_test(pairs, "all pairs")
    within = leakage_test(pairs[pairs["same_st"]].copy(), "pairs within the same ST")

    print("\nC1  LABEL LEAKAGE")
    print("-" * 72)
    for result in (overall, within):
        if not result["testable"]:
            print(f"  {result['label']}: not testable "
                  f"({result['n_sharing']} sharing, {result['n_apart']} other)")
            continue
        print(f"  {result['label']}  "
              f"({result['n_sharing']:,} sharing vs {result['n_apart']:,} other)")
        print(f"    median distance  : {result['median_sharing']:.6f} sharing, "
              f"{result['median_apart']:.6f} other")
        print(f"    P(sharing closer): "
              f"{result['probability_sharing_pair_is_closer']:.4f}")
        print(f"    Mann-Whitney p   : {result['p_value']:.3e}")

    out_pairs = out_dir / "pair_table.csv"
    pairs.to_csv(out_pairs, index=False, lineterminator="\n")
    summary = {
        "manifest": args.manifest,
        "sketch_size": args.sketch_size,
        "kmer": args.kmer,
        "scheme": args.scheme,
        "n_isolates": len(accessions),
        "n_pairs": int(len(pairs)),
        "n_typed": int(len(resolved)),
        "n_distinct_st": int(resolved.nunique()),
        "c1_all_pairs": overall,
        "c1_within_st": within,
        "mash_version": lock["tools"]["mash"]["observed"],
        "mlst_version": lock["tools"]["mlst"]["observed"],
    }
    (out_dir / "evaluation_summary.json").write_text(
        json.dumps(summary, indent=2, sort_keys=True) + "\n", encoding="utf-8", newline="\n"
    )
    print(f"\nWritten:\n  {out_pairs}\n  {out_dir / 'evaluation_summary.json'}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
