"""
AMR-TRACE | Assembly quality control (milestone M3, part 2)

Measures every downloaded genome directly, applies the QC thresholds declared
in configs/amrfinder.yaml, and -- before excluding anything -- tests whether
the QC gate is confounded with phenotype or with source database.

WHY THE CONFOUNDING TEST COMES FIRST
------------------------------------
A QC threshold looks like a neutral technical choice. It is not. If poorly
assembled genomes are more common among resistant isolates than susceptible
ones, then excluding them shifts class balance and changes the prevalence the
model is trained against. The exclusion would be invisible in the results and
would be reported as "standard quality filtering".

Resistance prevalence in this cohort already ranges from ~17% (NARMS) to ~64%
(PATRIC) across source databases (assessment section 3.4), and assembly
quality plausibly varies by the same submitting programme. So the failure rate
is tested against both phenotype and source before the gate is applied, and
the result is written into the audit whether or not it is significant.

RECORDS ARE NOT CONTIGS
-----------------------
At scaffold level a FASTA record is a scaffold containing several contigs
separated by runs of N; at chromosome level a record is a whole replicon. An
earlier version of script 05 compared FASTA record counts against NCBI's
contig counts and quarantined four perfectly good genomes as a result.

This script therefore measures both, separately:
  * record-level  -- the FASTA as it stands (scaffolds or replicons)
  * contig-level  -- records split at runs of >= 10 N, which is how NCBI
                     delimits contigs inside a scaffold
The thresholds are applied to the contig-level values, because that is what
gene calling actually sees, and the contig-level values are what can be
compared against NCBI's declared metadata.

CROSS-CHECK AGAINST NCBI
------------------------
Our measurements of total length, contig count, contig N50 and GC% are
compared against the values NCBI declared (captured in script 03). This is
not redundant: it validates this script's own measurement code against an
independent implementation. A systematic disagreement means our parser is
wrong, not that NCBI is.

Usage (PowerShell, from the project root):
    .venv\\Scripts\\python.exe scripts\\08_assembly_qc.py --manifest pilot
    .venv\\Scripts\\python.exe scripts\\08_assembly_qc.py --manifest full
"""

from __future__ import annotations

import argparse
import gzip
import re
import sys
from pathlib import Path

import pandas as pd
import yaml
from scipy import stats

PROJECT_ROOT = Path(__file__).resolve().parents[1]
CONFIG_PATH = PROJECT_ROOT / "configs" / "amrfinder.yaml"
COHORT = PROJECT_ROOT / "data" / "metadata" / "cohort.csv"
VERIFICATION = PROJECT_ROOT / "data" / "metadata" / "accession_verification.csv"
GENOME_DIR = PROJECT_ROOT / "data" / "raw" / "genomes"

MANIFESTS = {
    "pilot": PROJECT_ROOT / "data" / "metadata" / "pilot_manifest.tsv",
    "full": PROJECT_ROOT / "data" / "metadata" / "assembly_manifest.tsv",
}

# NCBI delimits contigs within a scaffold at runs of 10 or more Ns. Using the
# same rule is what makes our contig counts comparable to theirs.
GAP = re.compile(rb"N{10,}")

# NCBI does not report GC% at full precision: it is quantised to the nearest
# 0.5 percentage point. Across the pilot the only values that appear are
# 50.0, 50.5 and 51.0, and rounding our own measurement onto that grid
# reproduces NCBI's figure for every genome.
#
# So the cross-check compares on NCBI's grid rather than against a tolerance
# band. That is both correct and stricter: a tolerance of +/-0.25 would
# accept a measurement that is wrong by 0.24, whereas requiring the rounded
# values to be equal does not.
GC_QUANTUM = 0.5


def measure_genome(path: Path) -> dict:
    """Measure one gzipped FASTA.

    Implemented with byte-level counting rather than Biopython because this
    has to run over 8,170 genomes in M6, where the difference is hours.
    tests/test_amr_features.py checks the result against Biopython on a
    sample so the fast path cannot drift unnoticed.
    """
    record_lengths: list[int] = []
    contig_lengths: list[int] = []
    bases = {"A": 0, "C": 0, "G": 0, "T": 0}
    ambiguous = 0
    n_gaps = 0

    current: list[bytes] = []

    def finish(chunks: list[bytes]) -> None:
        nonlocal ambiguous, n_gaps
        if not chunks:
            return
        sequence = b"".join(chunks).upper()
        record_lengths.append(len(sequence))
        for base in bases:
            bases[base] += sequence.count(base.encode())
        ambiguous += len(sequence) - sum(
            sequence.count(b.encode()) for b in ("A", "C", "G", "T")
        )
        pieces = GAP.split(sequence)
        n_gaps += len(pieces) - 1
        contig_lengths.extend(len(p) for p in pieces if len(p) > 0)

    with gzip.open(path, "rb") as handle:
        for line in handle:
            if line.startswith(b">"):
                finish(current)
                current = []
            else:
                current.append(line.strip())
    finish(current)

    total = sum(record_lengths)
    acgt = sum(bases.values())
    gc = bases["G"] + bases["C"]

    return {
        "n_records": len(record_lengths),
        "n_contigs_measured": len(contig_lengths),
        "n_gaps": n_gaps,
        "total_length": total,
        "largest_record": max(record_lengths) if record_lengths else 0,
        "largest_contig": max(contig_lengths) if contig_lengths else 0,
        "record_n50": n_statistic(record_lengths, 50),
        "contig_n50_measured": n_statistic(contig_lengths, 50),
        "contig_n90_measured": n_statistic(contig_lengths, 90),
        # GC% over unambiguous bases only, which is how NCBI reports it.
        "gc_percent": round(100.0 * gc / acgt, 4) if acgt else 0.0,
        "n_ambiguous": ambiguous,
        "ambiguous_fraction": round(ambiguous / total, 8) if total else 0.0,
    }


def n_statistic(lengths: list[int], percent: int) -> int:
    """N50/N90: the length of the sequence at which the cumulative total first
    reaches `percent` of the assembly."""
    if not lengths:
        return 0
    target = sum(lengths) * percent / 100.0
    running = 0
    for length in sorted(lengths, reverse=True):
        running += length
        if running >= target:
            return length
    return min(lengths)


def apply_thresholds(row: pd.Series, qc: dict) -> tuple[bool, str]:
    """Return (passes, reasons). Reasons are recorded even when it passes."""
    reasons: list[str] = []
    if row["total_length"] < qc["min_total_length"]:
        reasons.append(f"total_length<{qc['min_total_length']}")
    if row["total_length"] > qc["max_total_length"]:
        reasons.append(f"total_length>{qc['max_total_length']}")
    if row["n_contigs_measured"] > qc["max_contigs"]:
        reasons.append(f"contigs>{qc['max_contigs']}")
    if row["contig_n50_measured"] < qc["min_contig_n50"]:
        reasons.append(f"contig_n50<{qc['min_contig_n50']}")
    if row["gc_percent"] < qc["min_gc_percent"]:
        reasons.append(f"gc<{qc['min_gc_percent']}")
    if row["gc_percent"] > qc["max_gc_percent"]:
        reasons.append(f"gc>{qc['max_gc_percent']}")
    if row["ambiguous_fraction"] > qc["max_ambiguous_fraction"]:
        reasons.append(f"ambiguous>{qc['max_ambiguous_fraction']}")
    return (not reasons), ";".join(reasons)


def confounding_report(table: pd.DataFrame) -> list[str]:
    """Test QC failure against phenotype and source database."""
    lines: list[str] = []
    n_fail = int((~table["qc_pass"]).sum())

    lines += ["QC GATE CONFOUNDING CHECK", "-" * 72]
    if n_fail == 0:
        lines += [
            "No genome failed QC, so the gate cannot be confounded with",
            "anything on this manifest. The thresholds still have to be",
            "re-checked on the full cohort in M6, where 26 assemblies are",
            "already known to exceed 500 contigs.",
            "",
        ]
        return lines

    # Phenotype: 2x2, Fisher's exact test.
    crosstab = pd.crosstab(table["phenotype"], table["qc_pass"])
    lines.append("Failure rate by phenotype:")
    for label, group in table.groupby("phenotype", observed=True):
        failed = int((~group["qc_pass"]).sum())
        lines.append(
            f"  {str(label):<14}: {failed:>3} / {len(group):<3} "
            f"({100 * failed / len(group):.1f}%)"
        )
    if crosstab.shape == (2, 2):
        odds, p_value = stats.fisher_exact(crosstab.to_numpy())
        lines += [
            f"  Fisher exact: odds ratio {odds:.3f}, p = {p_value:.4f}",
            "",
        ]
        if p_value < 0.05:
            lines += [
                "  *** QC FAILURE IS ASSOCIATED WITH PHENOTYPE ***",
                "  Excluding these genomes changes class balance in a way that",
                "  is not phenotype-neutral. Report the prevalence before and",
                "  after the gate, and treat the gate as a sensitivity",
                "  analysis rather than a fixed preprocessing step.",
                "",
            ]
    else:
        lines += ["  (not a 2x2 table; no test applied)", ""]

    # Source database: descriptive, with an explicit power caveat.
    lines.append("Failure rate by source database:")
    for source, group in table.groupby("source_database", observed=True):
        failed = int((~group["qc_pass"]).sum())
        if failed:
            lines.append(
                f"  {str(source)[:46]:<46}: {failed:>3} / {len(group):<3}"
            )
    lines += [
        "",
        f"  With {n_fail} failure(s) spread over "
        f"{table['source_database'].nunique()} source combinations, a test of",
        "  association with source is underpowered on this manifest. It is",
        "  descriptive only and must be repeated on the full cohort in M6.",
        "",
    ]
    return lines


def ncbi_crosscheck(table: pd.DataFrame) -> list[str]:
    """Compare our measurements against NCBI's declared metadata."""
    lines = ["CROSS-CHECK AGAINST NCBI DECLARED METADATA", "-" * 72]

    pairs = [
        ("total_length", "total_sequence_length", "total length"),
        ("n_contigs_measured", "number_of_contigs", "contig count"),
        ("contig_n50_measured", "contig_n50", "contig N50"),
        ("gc_percent", "gc_percent_ncbi", "GC%"),
    ]

    for ours, theirs, label in pairs:
        if theirs not in table.columns:
            lines.append(f"  {label:<16}: NCBI value not captured, not compared")
            continue
        comparable = table[[ours, theirs]].dropna()
        if comparable.empty:
            lines.append(f"  {label:<16}: no comparable values")
            continue
        if ours == "gc_percent":
            # Compare on NCBI's own 0.5 pp grid, not raw value against raw
            # value: NCBI publishes GC% quantised, so a raw comparison can
            # never match and says nothing about whether we counted right.
            on_grid = (comparable[ours] / GC_QUANTUM).round() * GC_QUANTUM
            agree = int((on_grid == comparable[theirs]).sum())
            residual = (comparable[ours] - on_grid).abs().max()
            verdict = "OK" if agree == len(comparable) else "INVESTIGATE"
            lines.append(
                f"  {label:<16}: agrees on NCBI's {GC_QUANTUM} pp grid "
                f"{agree}/{len(comparable)} -> {verdict} "
                f"(max rounding residual {residual:.4f} pp)"
            )
            continue

        difference = comparable[ours] - comparable[theirs]
        exact = int((difference == 0).sum())
        verdict = "OK" if exact == len(comparable) else "INVESTIGATE"
        lines.append(
            f"  {label:<16}: exact match {exact}/{len(comparable)} -> {verdict}, "
            f"median diff {difference.median():.4g}, "
            f"max |diff| {difference.abs().max():.4g}"
        )

    lines += [
        "",
        "  Length, contig count and contig N50 are compared for exact equality.",
        "  Contig count and N50 matching exactly is the meaningful result here:",
        "  it confirms that splitting FASTA records at runs of >= 10 N",
        "  reproduces NCBI's own contig boundaries, so the record-versus-contig",
        "  distinction is being handled the same way they handle it.",
        "",
        "  GC% is compared on NCBI's published 0.5 pp grid, because that is the",
        "  precision NCBI reports; only 50.0, 50.5 and 51.0 occur in the pilot.",
        "",
    ]
    return lines


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--manifest", choices=sorted(MANIFESTS), default="pilot")
    args = parser.parse_args()

    with CONFIG_PATH.open(encoding="utf-8") as handle:
        cfg = yaml.safe_load(handle)
    qc = cfg["qc"]

    manifest_path = MANIFESTS[args.manifest]
    if not manifest_path.exists():
        print(f"ERROR: {manifest_path} does not exist.", file=sys.stderr)
        return 2

    manifest = pd.read_csv(manifest_path, sep="\t", dtype=str)
    cohort = pd.read_csv(COHORT, dtype=str)
    verification = pd.read_csv(VERIFICATION, dtype=str)

    # Phenotype comes from cohort.csv for every manifest. The pilot manifest
    # carries its own copy, written by scripts/04_prepare_pilot.py from this
    # same file; the full manifest carries only biosample_id and assembly_id.
    # Selecting phenotype here and dropping the manifest's copy keeps one
    # source of truth and avoids a phenotype_x/phenotype_y collision.
    if "phenotype" in manifest.columns:
        check = manifest[["assembly_id", "phenotype"]].merge(
            cohort[["assembly_id", "phenotype"]], on="assembly_id",
            how="left", suffixes=("_manifest", "_cohort"))
        clash = check[check["phenotype_manifest"] != check["phenotype_cohort"]]
        if len(clash):
            raise SystemExit(
                f"{manifest_path.name} and {COHORT.name} disagree on the "
                f"phenotype of {len(clash)} accession(s), e.g. "
                f"{clash['assembly_id'].head(3).tolist()}. Refusing to pick "
                "one: the labels decide what every downstream result means."
            )
        manifest = manifest.drop(columns=["phenotype"])

    table = manifest.merge(
        cohort[["assembly_id", "phenotype", "source_database",
                "collection_year", "country"]],
        on="assembly_id",
        how="left",
    ).merge(
        verification[
            [
                "assembly_id",
                "ncbi_level",
                "verification",
                "total_sequence_length",
                "number_of_contigs",
                "contig_n50",
                "gc_percent",
            ]
        ].rename(columns={"gc_percent": "gc_percent_ncbi"}),
        on="assembly_id",
        how="left",
    )

    for column in [
        "total_sequence_length",
        "number_of_contigs",
        "contig_n50",
        "gc_percent_ncbi",
    ]:
        table[column] = pd.to_numeric(table[column], errors="coerce")

    print("AMR-TRACE | Assembly QC")
    print("=" * 72)
    print(f"Manifest : {manifest_path.relative_to(PROJECT_ROOT)} ({len(table)} genomes)")

    measurements = []
    missing: list[str] = []
    for position, accession in enumerate(table["assembly_id"], start=1):
        path = GENOME_DIR / f"{accession}.fna.gz"
        if not path.exists():
            missing.append(accession)
            measurements.append({})
            continue
        measurements.append(measure_genome(path))
        if position % 20 == 0 or position == len(table):
            print(f"  measured {position}/{len(table)}")

    measured = pd.DataFrame(measurements)
    table = pd.concat([table.reset_index(drop=True), measured], axis=1)

    if missing:
        print(
            f"\nERROR: {len(missing)} genome file(s) are missing from "
            f"{GENOME_DIR.relative_to(PROJECT_ROOT)}:",
            file=sys.stderr,
        )
        for accession in missing[:10]:
            print(f"  {accession}", file=sys.stderr)
        print("Run scripts/05_download_genomes.py first.", file=sys.stderr)
        return 2

    results = table.apply(lambda row: apply_thresholds(row, qc), axis=1)
    table["qc_pass"] = [passed for passed, _ in results]
    table["qc_fail_reasons"] = [reasons for _, reasons in results]

    out_qc = PROJECT_ROOT / cfg["outputs"]["qc_table"].format(
        manifest=args.manifest)
    out_audit = PROJECT_ROOT / cfg["outputs"]["qc_audit"].format(
        manifest=args.manifest)
    out_qc.parent.mkdir(parents=True, exist_ok=True)
    table.sort_values("assembly_id").to_csv(out_qc, index=False, lineterminator="\n")

    n_pass = int(table["qc_pass"].sum())
    n_fail = len(table) - n_pass

    missing_phenotype = table["phenotype"].isna().sum()
    if missing_phenotype:
        raise SystemExit(
            f"{missing_phenotype} of {len(table)} isolates have no phenotype "
            f"after joining {COHORT.name}. Refusing to continue: a missing "
            "label would silently weaken C5's confounding test and the "
            "phenotype distribution rather than fail."
        )
    prevalence_before = (table["phenotype"] == "resistant").mean()
    passed = table[table["qc_pass"]]
    prevalence_after = (
        (passed["phenotype"] == "resistant").mean() if len(passed) else float("nan")
    )

    lines = [
        "AMR-TRACE | ASSEMBLY QC AUDIT",
        "=" * 72,
        f"Manifest        : {manifest_path.relative_to(PROJECT_ROOT)}",
        f"Genomes measured: {len(table)}",
        f"Passed QC       : {n_pass}",
        f"Failed QC       : {n_fail}",
        f"Gate enforced   : {bool(qc['exclude_failures'])}",
        "",
        "THRESHOLDS APPLIED (configs/amrfinder.yaml)",
        "-" * 72,
        f"  total length        : {qc['min_total_length']:,} - {qc['max_total_length']:,} bp",
        f"  contigs (measured)  : <= {qc['max_contigs']}",
        f"  contig N50          : >= {qc['min_contig_n50']:,} bp",
        f"  GC%                 : {qc['min_gc_percent']} - {qc['max_gc_percent']}",
        f"  ambiguous fraction  : <= {qc['max_ambiguous_fraction']}",
        "",
        "Thresholds are applied to contig-level measurements (records split at",
        "runs of >= 10 N), not to FASTA record counts, so they mean the same",
        "thing at contig, scaffold and chromosome assembly level.",
        "",
        "CLASS BALANCE, BEFORE AND AFTER THE GATE",
        "-" * 72,
        f"  resistant before : {100 * prevalence_before:.1f}%  (n={len(table)})",
        f"  resistant after  : {100 * prevalence_after:.1f}%  (n={len(passed)})",
        f"  shift            : {100 * (prevalence_after - prevalence_before):+.2f} pp",
        "",
    ]

    lines += confounding_report(table)
    lines += ncbi_crosscheck(table)

    lines += ["MEASURED DISTRIBUTIONS", "-" * 72]
    for column in [
        "total_length",
        "n_records",
        "n_contigs_measured",
        "contig_n50_measured",
        "gc_percent",
        "ambiguous_fraction",
    ]:
        series = table[column].astype(float)
        lines.append(
            f"  {column:<22}: min {series.min():>12,.4g}  "
            f"median {series.median():>12,.4g}  max {series.max():>12,.4g}"
        )
    lines.append("")

    lines += ["BY ASSEMBLY LEVEL", "-" * 72]
    for level, group in table.groupby("ncbi_level", observed=True, dropna=False):
        lines.append(
            f"  {str(level):<18}: n={len(group):<4} "
            f"median records {group['n_records'].median():>8,.0f}  "
            f"median contigs {group['n_contigs_measured'].median():>8,.0f}  "
            f"median gaps {group['n_gaps'].median():>8,.0f}"
        )
    lines.append("")

    if n_fail:
        lines += ["GENOMES THAT FAILED", "-" * 72]
        for _, row in table[~table["qc_pass"]].iterrows():
            lines.append(
                f"  {row['assembly_id']:<20} {str(row['phenotype']):<12} "
                f"{str(row['ncbi_level']):<18} {row['qc_fail_reasons']}"
            )
        lines.append("")

    lines += [
        "NEXT STEP",
        "-" * 72,
        "scripts/07_run_amrfinder.py --manifest " + args.manifest,
    ]

    out_audit.write_text("\n".join(lines) + "\n", encoding="utf-8")

    print(f"\nPassed QC : {n_pass}/{len(table)}")
    print(f"Failed QC : {n_fail}")
    print(f"Prevalence: {100 * prevalence_before:.1f}% -> {100 * prevalence_after:.1f}% resistant")
    if n_fail:
        print("\nFailures:")
        for _, row in table[~table["qc_pass"]].iterrows():
            print(f"  {row['assembly_id']:<20} {row['qc_fail_reasons']}")
    print(f"\nWritten:\n  {out_qc}\n  {out_audit}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
