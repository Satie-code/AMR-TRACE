
from pathlib import Path

import duckdb
import pandas as pd

# ============================================================
# AMR-TRACE: Cohort Builder
# Organism: Escherichia coli
# Antibiotic: Tetracycline
# ============================================================

PROJECT_ROOT = Path(__file__).resolve().parents[1]

OUTPUT_DIR = PROJECT_ROOT / "data" / "metadata"
OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

DATA_URL = (
    "https://ftp.ebi.ac.uk/pub/databases/"
    "amr_portal/releases/2026-07/"
    "phenotype_genotype_merged.parquet"
)

COHORT_PATH = OUTPUT_DIR / "cohort.csv"
MANIFEST_PATH = OUTPUT_DIR / "assembly_manifest.tsv"
AUDIT_PATH = OUTPUT_DIR / "cohort_audit.txt"

QUERY = """
WITH phenotype_rows AS (
    SELECT
        TRIM(CAST(BioSample_ID AS VARCHAR)) AS biosample_id,
        TRIM(CAST(assembly_ID AS VARCHAR)) AS assembly_id,
        LOWER(TRIM(CAST(resistance_phenotype AS VARCHAR))) AS phenotype
    FROM read_parquet(?)
    WHERE LOWER(TRIM(CAST(species AS VARCHAR))) = 'escherichia coli'
      AND LOWER(TRIM(CAST(antibiotic_name AS VARCHAR))) = 'tetracycline'
      AND LOWER(TRIM(CAST(resistance_phenotype AS VARCHAR)))
          IN ('resistant', 'susceptible')
      AND BioSample_ID IS NOT NULL
      AND assembly_ID IS NOT NULL
),
per_assembly AS (
    SELECT
        biosample_id,
        assembly_id,
        COUNT(DISTINCT phenotype) AS phenotype_count,
        MIN(phenotype) AS phenotype
    FROM phenotype_rows
    GROUP BY biosample_id, assembly_id
)
SELECT
    biosample_id,
    assembly_id,
    phenotype
FROM per_assembly
WHERE phenotype_count = 1
ORDER BY biosample_id, assembly_id
"""

def main():
    print("AMR-TRACE | Cohort Builder")
    print("=" * 55)
    print("Reading phenotype/genotype dataset...")
    print("This requires internet access on the first run.")

    con = duckdb.connect()

    try:
        cohort = con.execute(QUERY, [DATA_URL]).df()
    finally:
        con.close()

    if cohort.empty:
        raise RuntimeError(
            "The cohort is empty. Check the source URL, column values, "
            "and phenotype filters."
        )

    cohort = cohort.drop_duplicates(
        subset=["biosample_id", "assembly_id", "phenotype"]
    )

    # A biosample linked to multiple assembly accessions needs review.
    assemblies_per_sample = cohort.groupby("biosample_id")[
        "assembly_id"
    ].nunique()

    samples_with_multiple_assemblies = int(
        (assemblies_per_sample > 1).sum()
    )

    # A single assembly should not have multiple phenotype labels.
    labels_per_assembly = cohort.groupby("assembly_id")[
        "phenotype"
    ].nunique()

    if (labels_per_assembly > 1).any():
        raise RuntimeError(
            "Conflicting phenotype labels remain for at least one assembly."
        )

    cohort.to_csv(COHORT_PATH, index=False)

    manifest = cohort[["biosample_id", "assembly_id"]].drop_duplicates()
    manifest.to_csv(MANIFEST_PATH, sep="\t", index=False)

    counts = cohort["phenotype"].value_counts().to_dict()

    audit = [
        "AMR-TRACE COHORT AUDIT",
        "=" * 40,
        f"Organism: Escherichia coli",
        f"Antibiotic: tetracycline",
        f"Eligible assembly records: {len(cohort)}",
        f"Unique BioSample IDs: {cohort['biosample_id'].nunique()}",
        f"Unique assembly IDs: {cohort['assembly_id'].nunique()}",
        f"Resistant: {counts.get('resistant', 0)}",
        f"Susceptible: {counts.get('susceptible', 0)}",
        f"Samples linked to multiple assemblies: "
        f"{samples_with_multiple_assemblies}",
        "",
        "IMPORTANT:",
        "- These are phenotype records linked to assemblies.",
        "- Genome download and quality checks have not yet occurred.",
        "- Cohort independence and genomic relatedness remain to be assessed.",
        "- This cohort is provisional until reconciled with the earlier audit.",
    ]

    AUDIT_PATH.write_text("\n".join(audit) + "\n", encoding="utf-8")

    print("\nCohort counts:")
    print(cohort["phenotype"].value_counts().to_string())

    print(f"\nEligible records: {len(cohort)}")
    print(f"Unique samples: {cohort['biosample_id'].nunique()}")
    print(f"Unique assemblies: {cohort['assembly_id'].nunique()}")
    print(
        "Samples linked to multiple assemblies:",
        samples_with_multiple_assemblies,
    )

    print("\nFiles written:")
    print(f"  Cohort:  {COHORT_PATH}")
    print(f"  Manifest: {MANIFEST_PATH}")
    print(f"  Audit:   {AUDIT_PATH}")

if __name__ == "__main__":
    main()
