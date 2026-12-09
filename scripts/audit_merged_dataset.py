import duckdb

URL = (
    "https://ftp.ebi.ac.uk/pub/databases/"
    "amr_portal/releases/2026-07/"
    "phenotype_genotype_merged.parquet"
)

con = duckdb.connect()

query = """
WITH isolate_labels AS (
    SELECT
        BioSample_ID,
        assembly_ID,
        LOWER(resistance_phenotype) AS phenotype
    FROM read_parquet(?)
    WHERE LOWER(species) = 'escherichia coli'
      AND LOWER(antibiotic_name) = 'tetracycline'
      AND LOWER(resistance_phenotype)
          IN ('resistant', 'susceptible')
    GROUP BY BioSample_ID, assembly_ID,
             LOWER(resistance_phenotype)
),
sample_labels AS (
    SELECT
        BioSample_ID,
        assembly_ID,
        COUNT(DISTINCT phenotype) AS label_count,
        MIN(phenotype) AS phenotype
    FROM isolate_labels
    GROUP BY BioSample_ID, assembly_ID
)
SELECT
    phenotype,
    COUNT(*) AS assembly_count
FROM sample_labels
WHERE label_count = 1
GROUP BY phenotype
ORDER BY phenotype
"""

print(con.execute(query, [URL]).df().to_string(index=False))