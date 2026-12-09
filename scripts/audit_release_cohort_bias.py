"""
AMR-TRACE | Release audit: cohort source, selection bias and label provenance.

Read-only audit of the EMBL-EBI AMR Portal 2026-07 release for
E. coli + tetracycline. It answers three questions raised in the project
assessment (docs/00_project_assessment.md):

1. Why does the R/S audit report 3,918 samples while 01_build_cohort.py
   produces 3,917?
2. Is phenotype_genotype_merged.parquet a representative cohort source, or is
   it conditioned on genotype (selection bias)?
3. How well does a trivial rule ("acquired tet gene present -> resistant")
   already perform? Any ML model must be compared against this baseline.

The numbers in section 3 use the portal's own AMRFinderPlus annotations. They
are EXPLORATORY and must be re-derived after independent genome processing.

Usage (PowerShell, from the project root):
    .venv\\Scripts\\python.exe scripts\\audit_release_cohort_bias.py
"""

from pathlib import Path

import duckdb

RELEASE = "2026-07"
BASE = f"https://ftp.ebi.ac.uk/pub/databases/amr_portal/releases/{RELEASE}/"
PHENOTYPE = BASE + "phenotype.parquet"
GENOTYPE = BASE + "genotype.parquet"
MERGED = BASE + "phenotype_genotype_merged.parquet"

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "data" / "metadata" / f"release_audit_{RELEASE}.txt"

lines: list[str] = []


def emit(text: str = "") -> None:
    print(text)
    lines.append(text)


def table(con: duckdb.DuckDBPyConnection, title: str, sql: str) -> None:
    emit(f"\n=== {title} ===")
    emit(con.execute(sql).df().to_string(index=False))


def main() -> None:
    con = duckdb.connect()
    con.execute("SET enable_progress_bar = false")
    con.execute("SET http_retries = 10")
    con.execute("SET http_retry_wait_ms = 2000")
    con.execute("SET http_timeout = 120")

    emit(f"AMR-TRACE release audit | AMR Portal {RELEASE} | E. coli + tetracycline")
    emit("=" * 72)

    # --- Load the slices once -------------------------------------------------
    con.execute(f"""
        CREATE TABLE ph AS SELECT * FROM read_parquet('{PHENOTYPE}')
        WHERE lower(trim(species)) = 'escherichia coli'
          AND lower(trim(antibiotic_name)) = 'tetracycline'""")
    con.execute(f"""
        CREATE TABLE mg AS SELECT * FROM read_parquet('{MERGED}')
        WHERE lower(trim(species)) = 'escherichia coli'
          AND lower(trim(antibiotic_name)) = 'tetracycline'""")
    con.execute(f"""
        CREATE TABLE ge AS
        SELECT assembly_ID, amr_element_symbol, element_subtype, class,
               antibiotic_name, annotation_tool_version, annotation_tool_mode
        FROM read_parquet('{GENOTYPE}')
        WHERE lower(species) = 'escherichia coli'""")

    # One label set per (sample, assembly), for each table.
    for name in ("ph", "mg"):
        con.execute(f"""
            CREATE TABLE {name}_lab AS
            SELECT BioSample_ID, assembly_ID,
                   string_agg(DISTINCT lower(resistance_phenotype), '+'
                              ORDER BY lower(resistance_phenotype)) AS labels
            FROM {name}
            WHERE assembly_ID IS NOT NULL AND trim(assembly_ID) <> ''
            GROUP BY ALL""")

    # --- Q1: the 3,918 vs 3,917 discrepancy ---------------------------------
    emit("\n##### Q1. Reconciling 3,918 (R/S audit) vs 3,917 (cohort) #####")
    table(con, "MERGED: label combinations per (sample, assembly)",
          "SELECT labels, count(*) AS n FROM mg_lab GROUP BY ALL ORDER BY n DESC")
    table(con, "MERGED: conflicting R+S record(s) dropped by 01_build_cohort.py", """
        SELECT BioSample_ID, assembly_ID, resistance_phenotype, ast_standard,
               laboratory_typing_method, measurement_sign, measurement,
               measurement_units, database
        FROM mg
        WHERE (BioSample_ID, assembly_ID) IN (
            SELECT (BioSample_ID, assembly_ID) FROM mg_lab
            WHERE labels = 'resistant+susceptible')
        GROUP BY ALL ORDER BY 1, 3""")

    # --- Q2: is the merged table a biased cohort source? ---------------------
    emit("\n##### Q2. Cohort source: phenotype.parquet vs merged #####")
    table(con, "PHENOTYPE table: label combinations per (sample, assembly)",
          "SELECT labels, count(*) AS n FROM ph_lab GROUP BY ALL ORDER BY n DESC")
    table(con, "PHENOTYPE: samples linked to >1 assembly, assemblies linked to >1 sample", """
        SELECT
          (SELECT count(*) FROM (SELECT BioSample_ID FROM ph_lab GROUP BY 1
                                 HAVING count(DISTINCT assembly_ID) > 1)) AS samples_multi_assembly,
          (SELECT count(*) FROM (SELECT assembly_ID FROM ph_lab GROUP BY 1
                                 HAVING count(DISTINCT BioSample_ID) > 1)) AS assemblies_multi_sample""")
    table(con, "Share of PHENOTYPE R/S isolates that appear in MERGED", """
        WITH p AS (SELECT * FROM ph_lab WHERE labels IN ('resistant', 'susceptible'))
        SELECT p.labels, count(*) AS phenotype_isolates,
               count(m.BioSample_ID) AS in_merged,
               round(100.0 * count(m.BioSample_ID) / count(*), 1) AS pct_in_merged
        FROM p LEFT JOIN (SELECT DISTINCT BioSample_ID, assembly_ID FROM mg) m
          USING (BioSample_ID, assembly_ID)
        GROUP BY ALL ORDER BY 1""")
    table(con, "PHENOTYPE R/S: AST standard x typing method (isolates)", """
        SELECT coalesce(ast_standard, '<null>') AS ast_standard,
               coalesce(laboratory_typing_method, '<null>') AS method,
               count(DISTINCT BioSample_ID) FILTER (WHERE lower(resistance_phenotype) = 'resistant') AS R,
               count(DISTINCT BioSample_ID) FILTER (WHERE lower(resistance_phenotype) = 'susceptible') AS S
        FROM ph
        WHERE assembly_ID IS NOT NULL
          AND lower(resistance_phenotype) IN ('resistant', 'susceptible')
        GROUP BY ALL ORDER BY R + S DESC""")

    # --- Q3: genotype coverage and the trivial-rule baseline -----------------
    emit("\n##### Q3. Genotype coverage and rule-based baseline (EXPLORATORY) #####")
    table(con, "GENOTYPE (E. coli): annotation pipeline version / mode", """
        SELECT annotation_tool_version, annotation_tool_mode,
               count(DISTINCT assembly_ID) AS assemblies
        FROM ge GROUP BY ALL ORDER BY assemblies DESC""")

    con.execute("""
        CREATE TABLE f AS
        SELECT c.BioSample_ID, c.assembly_ID, c.labels,
          EXISTS (SELECT 1 FROM ge WHERE ge.assembly_ID = c.assembly_ID) AS processed,
          EXISTS (SELECT 1 FROM ge WHERE ge.assembly_ID = c.assembly_ID
                    AND element_subtype = 'AMR' AND upper(class) = 'TETRACYCLINE') AS acquired_tet,
          EXISTS (SELECT 1 FROM ge WHERE ge.assembly_ID = c.assembly_ID
                    AND amr_element_symbol = 'marR_S3N') AS marR_S3N
        FROM ph_lab c
        WHERE c.labels IN ('resistant', 'susceptible')""")

    table(con, "Isolates with no AMRFinderPlus rows in genotype table",
          "SELECT labels, count(*) AS n FROM f WHERE NOT processed GROUP BY ALL ORDER BY 1")
    table(con, "Rule 'acquired tet gene present -> R' vs phenotype (processed genomes)",
          "SELECT labels, acquired_tet, count(*) AS n FROM f WHERE processed GROUP BY ALL ORDER BY 1, 2")
    tp, fn, tn, fp = con.execute("""
        SELECT sum((labels = 'resistant' AND acquired_tet)::INT),
               sum((labels = 'resistant' AND NOT acquired_tet)::INT),
               sum((labels = 'susceptible' AND NOT acquired_tet)::INT),
               sum((labels = 'susceptible' AND acquired_tet)::INT)
        FROM f WHERE processed""").fetchone()
    sens, spec = tp / (tp + fn), tn / (tn + fp)
    emit(f"TP={tp} FN={fn} TN={tn} FP={fp} | sensitivity={sens:.4f} "
         f"specificity={spec:.4f} balanced_accuracy={(sens + spec) / 2:.4f}")
    emit(f"Discordant isolates: {fn + fp} of {tp + fn + tn + fp} "
         f"({100 * (fn + fp) / (tp + fn + tn + fp):.2f}%)")

    table(con, "marR_S3N carriage by phenotype (processed genomes)",
          "SELECT labels, marR_S3N, count(*) AS n FROM f WHERE processed GROUP BY ALL ORDER BY 1, 2")
    table(con, "MERGED cohort: susceptible isolates by tetracycline-linked element", """
        SELECT amr_element_symbol, count(DISTINCT BioSample_ID) AS susceptible_isolates
        FROM mg WHERE lower(resistance_phenotype) = 'susceptible'
        GROUP BY ALL ORDER BY susceptible_isolates DESC""")
    table(con, "Resistance prevalence by phenotype source database (top 10)", """
        WITH s AS (
            SELECT BioSample_ID, assembly_ID, string_agg(DISTINCT database, '|') AS db
            FROM ph GROUP BY ALL)
        SELECT s.db, count(*) AS n, round(100 * avg((f.labels = 'resistant')::INT), 1) AS pct_R
        FROM f JOIN s USING (BioSample_ID, assembly_ID)
        GROUP BY ALL ORDER BY n DESC LIMIT 10""")

    con.close()
    OUT.write_text("\n".join(lines) + "\n", encoding="utf-8")
    print(f"\nAudit written to: {OUT}")


if __name__ == "__main__":
    main()
