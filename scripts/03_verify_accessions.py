"""
AMR-TRACE | Accession verification against NCBI (milestone M2, part 1)

scripts/02_validate_assemblies.py checks only that accessions LOOK like
assembly accessions. This script asks NCBI what it actually knows about each
one, before any genome is downloaded.

Four checks, each of which can silently corrupt the study if skipped:

1. EXISTENCE. An accession absent from NCBI's reply does not exist there (the
   CLI drops unknown accessions without error). Those isolates cannot
   contribute genomic features and must be dropped explicitly.
2. STATUS. A suppressed or replaced assembly may have been withdrawn for
   contamination or misidentification. Using one silently imports a known-bad
   genome.
3. SAMPLE LINKAGE. NCBI reports the BioSample each assembly belongs to. If it
   disagrees with the cohort's mapping, the phenotype label would be attached
   to the wrong genome -- the single worst failure available here, because the
   pipeline would still run and the model would train on mislabelled data.
4. ORGANISM. NCBI's own taxonomy call, independent of the submitter-declared
   species used to build the cohort. This is how the Shigella/E. coli boundary
   issue (assessment section 3.6) shows up from a third source.

It also collects assembly statistics (contig N50, contig count, total length,
GC%) so that QC screening happens BEFORE downloading rather than after, which
is both faster and cheaper.

No genome is downloaded here. Output feeds scripts/04_prepare_pilot.py.

Usage (PowerShell, from the project root):
    .venv\\Scripts\\python.exe scripts\\03_verify_accessions.py
    .venv\\Scripts\\python.exe scripts\\03_verify_accessions.py --limit 200
"""

from __future__ import annotations

import argparse
import json
import subprocess
import sys
import tempfile
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
MANIFEST = ROOT / "data" / "metadata" / "assembly_manifest.tsv"
COHORT = ROOT / "data" / "metadata" / "cohort.csv"
OUT_CSV = ROOT / "data" / "metadata" / "accession_verification.csv"
OUT_AUDIT = ROOT / "data" / "metadata" / "accession_verification_audit.txt"
DATASETS = ROOT / "tools" / "datasets.exe"

BATCH_SIZE = 500
EXPECTED_ORGANISM = "escherichia coli"


def query_ncbi(accessions: list[str]) -> list[dict]:
    """Return NCBI's JSON records for a batch of accessions.

    Accessions are passed via a temporary input file rather than argv: 8,000
    accessions would exceed the Windows command-line length limit.
    """
    with tempfile.NamedTemporaryFile(
        "w", suffix=".txt", delete=False, encoding="utf-8"
    ) as handle:
        handle.write("\n".join(accessions))
        input_path = handle.name

    try:
        proc = subprocess.run(
            [
                str(DATASETS), "summary", "genome", "accession",
                "--inputfile", input_path,
                "--as-json-lines",
            ],
            capture_output=True,
            text=True,
            timeout=600,
        )
    finally:
        Path(input_path).unlink(missing_ok=True)

    if proc.returncode != 0:
        raise RuntimeError(
            f"datasets CLI failed (exit {proc.returncode}): {proc.stderr[:500]}"
        )

    records = []
    for line in proc.stdout.splitlines():
        line = line.strip()
        if not line.startswith("{"):
            continue  # version notices and other chatter
        try:
            records.append(json.loads(line))
        except json.JSONDecodeError:
            continue
    return records


def flatten(record: dict) -> dict:
    info = record.get("assembly_info", {}) or {}
    stats = record.get("assembly_stats", {}) or {}
    organism = record.get("organism", {}) or {}
    return {
        "assembly_id": record.get("accession"),
        "ncbi_status": info.get("assembly_status"),
        "ncbi_level": info.get("assembly_level"),
        "ncbi_biosample": (info.get("biosample", {}) or {}).get("accession"),
        "ncbi_organism": organism.get("organism_name"),
        "ncbi_taxid": organism.get("tax_id"),
        "assembly_method": info.get("assembly_method"),
        "paired_accession": record.get("paired_accession"),
        "contig_n50": stats.get("contig_n50"),
        "number_of_contigs": stats.get("number_of_contigs"),
        # Recorded because FASTA record count equals contigs only at Contig
        # level; at Scaffold/Chromosome level the records are scaffolds or
        # replicons. Script 05 relies on ncbi_level to tell these apart.
        "number_of_scaffolds": stats.get("number_of_scaffolds"),
        "number_of_component_sequences": stats.get("number_of_component_sequences"),
        "total_sequence_length": stats.get("total_sequence_length"),
        "gc_percent": stats.get("gc_percent"),
        "genome_coverage": stats.get("genome_coverage"),
    }


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--limit", type=int, default=None,
        help="verify only the first N accessions (for a quick trial run)",
    )
    args = parser.parse_args()

    if not DATASETS.exists():
        raise SystemExit(
            f"NCBI datasets CLI not found at {DATASETS}.\n"
            "Download it from "
            "https://ftp.ncbi.nlm.nih.gov/pub/datasets/command-line/LATEST/win64/datasets.exe"
        )

    manifest = pd.read_csv(MANIFEST, sep="\t", dtype=str)
    if args.limit:
        manifest = manifest.head(args.limit)
    accessions = manifest["assembly_id"].tolist()

    print("AMR-TRACE | Accession verification against NCBI")
    print("=" * 72)
    print(f"Accessions to verify : {len(accessions)}")
    print(f"Batch size           : {BATCH_SIZE}")
    print("No genomes are downloaded by this script.\n")

    records: list[dict] = []
    for start in range(0, len(accessions), BATCH_SIZE):
        batch = accessions[start:start + BATCH_SIZE]
        got = query_ncbi(batch)
        records.extend(flatten(r) for r in got)
        print(
            f"  batch {start // BATCH_SIZE + 1:>3}: "
            f"requested {len(batch):>4}, returned {len(got):>4}"
        )

    ncbi = pd.DataFrame(records).drop_duplicates(subset=["assembly_id"])

    # Left join keeps accessions NCBI did not return, which is how
    # non-existence is detected.
    merged = manifest.merge(ncbi, on="assembly_id", how="left")

    merged["found_at_ncbi"] = merged["ncbi_status"].notna()
    merged["status_current"] = merged["ncbi_status"].eq("current")
    merged["biosample_matches"] = (
        merged["ncbi_biosample"].str.strip().eq(merged["biosample_id"].str.strip())
    )
    merged["organism_matches"] = (
        merged["ncbi_organism"].fillna("").str.lower()
        .str.startswith(EXPECTED_ORGANISM)
    )

    def verdict(row: pd.Series) -> str:
        if not row["found_at_ncbi"]:
            return "not_found_at_ncbi"
        if not row["status_current"]:
            return f"status_{row['ncbi_status']}"
        if not row["biosample_matches"]:
            return "biosample_mismatch"
        if not row["organism_matches"]:
            return "organism_mismatch"
        return "ok"

    merged["verification"] = merged.apply(verdict, axis=1)
    merged.to_csv(OUT_CSV, index=False)

    # --- Summary ----------------------------------------------------------
    counts = merged["verification"].value_counts()
    n = len(merged)
    n_ok = int(counts.get("ok", 0))

    lines = [
        "AMR-TRACE ACCESSION VERIFICATION AUDIT",
        "=" * 72,
        f"Accessions checked : {n}",
        f"Usable ('ok')      : {n_ok}  ({100 * n_ok / n:.1f}%)",
        "",
        "VERDICTS",
        "-" * 72,
    ]
    for verdict_name, count in counts.items():
        lines.append(f"  {verdict_name:<28}: {count}")

    lines += ["", "NCBI ASSEMBLY LEVEL", "-" * 72]
    for level, count in merged["ncbi_level"].value_counts(dropna=False).items():
        lines.append(f"  {str(level):<28}: {count}")

    lines += ["", "ORGANISM AS REPORTED BY NCBI", "-" * 72]
    for org, count in merged["ncbi_organism"].value_counts(dropna=False).head(15).items():
        lines.append(f"  {str(org):<40}: {count}")

    ok = merged[merged["verification"].eq("ok")]
    if not ok.empty:
        stats = ok[["contig_n50", "number_of_contigs",
                    "total_sequence_length", "gc_percent"]].describe()
        lines += [
            "", "ASSEMBLY STATISTICS (usable accessions, pre-download)",
            "-" * 72, stats.to_string(),
            "",
            "These support QC thresholds being set BEFORE download. Typical",
            "E. coli genome length is ~4.6-5.5 Mb and GC ~50.5%; values far",
            "outside that range suggest contamination or misassembly.",
        ]

    lines += [
        "", "NOTES", "-" * 72,
        "- Existence is inferred from absence in NCBI's reply: the datasets",
        "  CLI drops unknown accessions without reporting an error.",
        "- A biosample_mismatch means NCBI links the assembly to a different",
        "  BioSample than the cohort does. Such isolates must NOT be used:",
        "  the phenotype label would be attached to the wrong genome.",
        "- organism_mismatch reflects NCBI taxonomy, which is independent of",
        "  the submitter-declared species used to build the cohort. Shigella",
        "  appearing here is expected (assessment section 3.6, Decision 3).",
        "- Verification does not guarantee the FASTA downloads successfully;",
        "  that is confirmed per genome by the download ledger in script 05.",
        "",
        "NEXT STEP", "-" * 72,
        "scripts/04_prepare_pilot.py -- stratified pilot selection.",
    ]

    OUT_AUDIT.write_text("\n".join(lines) + "\n", encoding="utf-8")

    print("\nVerdicts:")
    for verdict_name, count in counts.items():
        print(f"  {verdict_name:<28}: {count}")
    print(f"\nUsable: {n_ok} / {n} ({100 * n_ok / n:.1f}%)")
    print(f"\nWritten:\n  {OUT_CSV}\n  {OUT_AUDIT}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
