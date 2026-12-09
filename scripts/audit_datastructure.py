import duckdb

URL = (
    "https://ftp.ebi.ac.uk/pub/databases/"
    "amr_portal/releases/2026-07/"
    "phenotype_genotype_merged.parquet"
)

con = duckdb.connect()

query = """
SELECT
    COUNT(*) AS total_rows,
    COUNT(DISTINCT BioSample_ID) AS unique_samples,
    COUNT(DISTINCT assembly_ID) AS unique_assemblies,
    COUNT(*) FILTER (
        WHERE assembly_ID IS NOT NULL
          AND TRIM(CAST(assembly_ID AS VARCHAR)) <> ''
    ) AS rows_with_assembly,
    COUNT(*) FILTER (
        WHERE gene_symbol IS NOT NULL
          AND TRIM(CAST(gene_symbol AS VARCHAR)) <> ''
    ) AS rows_with_gene_symbol,
    COUNT(DISTINCT gene_symbol) AS unique_gene_symbols,
    COUNT(DISTINCT element_type) AS unique_element_types
FROM read_parquet(?)
WHERE LOWER(species) = 'escherichia coli'
  AND LOWER(antibiotic_name) = 'tetracycline'
  AND LOWER(resistance_phenotype) IN ('resistant', 'susceptible')
"""

print(con.execute(query, [URL]).df().to_string(index=False))

print("\n=== SAMPLE GENOMIC ANNOTATIONS ===")

sample_query = """
SELECT
    BioSample_ID,
    assembly_ID,
    resistance_phenotype,
    gene_symbol,
    amr_element_symbol,
    element_type
FROM read_parquet(?)
WHERE LOWER(species) = 'escherichia coli'
  AND LOWER(antibiotic_name) = 'tetracycline'
  AND LOWER(resistance_phenotype) IN ('resistant', 'susceptible')
LIMIT 15
"""

print(con.execute(sample_query, [URL]).df().to_string(index=False))