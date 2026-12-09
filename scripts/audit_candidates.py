
import duckdb

URL = (
    "https://ftp.ebi.ac.uk/pub/databases/"
    "amr_portal/releases/2026-07/"
    "phenotype_genotype_merged.parquet"
)

con = duckdb.connect()

query = """
WITH base AS (
    SELECT
        BioSample_ID,
        assembly_ID,
        antibiotic_name,
        resistance_phenotype
    FROM read_parquet(?)
    WHERE LOWER(species) = 'escherichia coli'
      AND LOWER(antibiotic_name) IN ('ciprofloxacin', 'tetracycline')
      AND LOWER(resistance_phenotype)
          IN ('resistant', 'susceptible', 'intermediate')
),
isolate_drug AS (
    SELECT
        BioSample_ID,
        assembly_ID,
        antibiotic_name,
        COUNT(DISTINCT LOWER(resistance_phenotype)) AS label_count,
        MIN(LOWER(resistance_phenotype)) AS phenotype
    FROM base
    GROUP BY BioSample_ID, assembly_ID, antibiotic_name
)
SELECT
    antibiotic_name,
    phenotype,
    COUNT(*) AS isolate_drug_records,
    COUNT(DISTINCT BioSample_ID) AS distinct_samples
FROM isolate_drug
WHERE label_count = 1
GROUP BY antibiotic_name, phenotype
ORDER BY antibiotic_name, phenotype
"""

print("=== UNAMBIGUOUS ISOLATE-DRUG RECORDS ===")
print(con.execute(query, [URL]).df().to_string(index=False))

conflicts = """
WITH base AS (
    SELECT BioSample_ID, assembly_ID, antibiotic_name,
           LOWER(resistance_phenotype) AS phenotype
    FROM read_parquet(?)
    WHERE LOWER(species) = 'escherichia coli'
      AND LOWER(antibiotic_name) IN ('ciprofloxacin', 'tetracycline')
      AND LOWER(resistance_phenotype)
          IN ('resistant', 'susceptible', 'intermediate')
)
SELECT
    antibiotic_name,
    COUNT(*) AS isolate_drug_records_with_conflicting_labels
FROM (
    SELECT BioSample_ID, assembly_ID, antibiotic_name
    FROM base
    GROUP BY BioSample_ID, assembly_ID, antibiotic_name
    HAVING COUNT(DISTINCT phenotype) > 1
)
GROUP BY antibiotic_name
ORDER BY antibiotic_name
"""

print("\n=== CONFLICTING PHENOTYPE LABELS ===")
print(con.execute(conflicts, [URL]).df().to_string(index=False))
