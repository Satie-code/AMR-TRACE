
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
MANIFEST = ROOT / "data" / "metadata" / "assembly_manifest.tsv"
OUTPUT = ROOT / "data" / "metadata" / "assembly_accession_audit.csv"


def main():
    manifest = pd.read_csv(MANIFEST, sep="\t", dtype=str)

    manifest["assembly_id"] = (
        manifest["assembly_id"].fillna("").str.strip()
    )

    manifest["accession_format_valid"] = manifest["assembly_id"].str.match(
        r"^GC[AF]_\d+\.\d+$",
        na=False,
    )

    manifest["accession_prefix"] = manifest["assembly_id"].str.extract(
        r"^(GCA|GCF)_",
        expand=False,
    )

    manifest["accession_version"] = manifest["assembly_id"].str.extract(
        r"\.(\d+)$",
        expand=False,
    )

    manifest["accession_check_status"] = manifest[
        "accession_format_valid"
    ].map({
        True: "format_valid_not_yet_verified",
        False: "invalid_or_missing_format",
    })

    manifest.to_csv(OUTPUT, index=False)

    print("AMR-TRACE assembly accession audit")
    print("=" * 45)
    print(f"Manifest records: {len(manifest)}")
    print(f"Unique accessions: {manifest['assembly_id'].nunique()}")
    print(
        "Format-valid accessions:",
        int(manifest["accession_format_valid"].sum()),
    )
    print("\nAccession prefixes:")
    print(manifest["accession_prefix"].value_counts(dropna=False))
    print(f"\nAudit written to: {OUTPUT}")
    print(
        "\nNote: format validation does not confirm that an accession "
        "exists in NCBI or that its genome can be downloaded."
    )


if __name__ == "__main__":
    main()
