
import duckdb

URL = (
    "https://ftp.ebi.ac.uk/pub/databases/"
    "amr_portal/releases/2026-07/"
    "phenotype_genotype_merged.parquet"
)

con = duckdb.connect()

# 1. Inspect species labels and record counts.
print("\n=== ESCHERICHIA SPECIES ===")
print(con.execute("""
    SELECT species, organism, COUNT(*) AS rows
    FROM read_parquet(?)
    WHERE LOWER(COALESCE(species, '') || ' ' ||
                COALESCE(organism, '')) LIKE '%escherichia%'
    GROUP BY species, organism
    ORDER BY rows DESC
    LIMIT 30
""", [URL]).df().to_string(index=False))

# 2. Inspect antibiotic names for Escherichia records.
print("\n=== ANTIBIOTIC LABELS ===")
print(con.execute("""
    SELECT antibiotic_name, resistance_phenotype,
           COUNT(*) AS rows,
           COUNT(DISTINCT BioSample_ID) AS samples
    FROM read_parquet(?)
    WHERE LOWER(COALESCE(species, '') || ' ' ||
                COALESCE(organism, '')) LIKE '%escherichia%'
    GROUP BY antibiotic_name, resistance_phenotype
    ORDER BY rows DESC
    LIMIT 100
""", [URL]).df().to_string(index=False))

# 3. Check how many records have the required fields.
print("\n=== DATA COMPLETENESS ===")
print(con.execute("""
    SELECT
        COUNT(*) AS total_rows,
        COUNT(DISTINCT BioSample_ID) AS unique_samples,
        COUNT(DISTINCT assembly_ID) AS unique_assemblies,
        COUNT(*) FILTER (
            WHERE resistance_phenotype IS NOT NULL
        ) AS rows_with_phenotype,
        COUNT(*) FILTER (
            WHERE antibiotic_name IS NOT NULL
        ) AS rows_with_antibiotic,
        COUNT(*) FILTER (
            WHERE antibiotic_ontology IS NOT NULL
        ) AS rows_with_antibiotic_id
    FROM read_parquet(?)
""", [URL]).df().to_string(index=False))
