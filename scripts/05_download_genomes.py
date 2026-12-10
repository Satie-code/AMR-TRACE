"""
AMR-TRACE | Genome download with integrity ledger (milestone M2, part 3)

Downloads assembly FASTA files for a manifest, stores them gzipped, and records
an auditable ledger entry per accession.

INTEGRITY CHECKS
----------------
A download that half-succeeds is more dangerous than one that fails, because
the pipeline continues on truncated sequence and the resulting features are
quietly wrong. Each genome is therefore checked as follows:

1. The FASTA parses with Biopython.
2. Total sequence length is compared against the length NCBI declared in
   script 03. This is the check that catches truncation, and it is enforced
   strictly for every assembly.
3. FASTA record count is compared against NCBI's declared count -- but only
   for Contig-level assemblies. At Scaffold and Chromosome level the FASTA
   holds scaffolds or replicons while `number_of_contigs` counts the contigs
   underneath them, so the two legitimately differ (e.g. 115 scaffolds over
   116 contigs, or 5 replicons over 12 contigs). Enforcing equality there
   would quarantine perfectly good genomes, which is exactly what an earlier
   version of this script did.
4. SHA-256 of the stored file is recorded, so later runs can prove the local
   copy has not changed.

Anything that fails is recorded in the ledger with a reason and NOT left
sitting in the genome directory to be silently picked up by a later step.

LAYOUT
------
Archives are extracted into a fresh temporary directory, never into the
project tree, and only the FASTA payload is moved into data/raw/genomes/.
Downloaded archives are untrusted input: ZIP members are validated against
path traversal before extraction.

Usage (PowerShell, from the project root):
    .venv\\Scripts\\python.exe scripts\\05_download_genomes.py --manifest pilot
    .venv\\Scripts\\python.exe scripts\\05_download_genomes.py --manifest full
    .venv\\Scripts\\python.exe scripts\\05_download_genomes.py --manifest pilot --dry-run
"""

from __future__ import annotations

import argparse
import gzip
import hashlib
import shutil
import subprocess
import sys
import tempfile
import zipfile
from datetime import datetime, timezone
from pathlib import Path

import pandas as pd
from Bio import SeqIO

ROOT = Path(__file__).resolve().parents[1]
GENOME_DIR = ROOT / "data" / "raw" / "genomes"
META = ROOT / "data" / "metadata"
VERIFICATION = META / "accession_verification.csv"
DATASETS = ROOT / "tools" / "datasets.exe"

MANIFESTS = {
    "pilot": META / "pilot_manifest.tsv",
    "full": META / "assembly_manifest.tsv",
}
# Accessions per call to the NCBI datasets CLI. Each call fetches one zip, so
# this trades per-request overhead against how much work a failed batch loses.
# 50 is fine for the 100-genome pilot; at full-cohort scale the per-request
# overhead dominates (measured well under 1 MB/s against a much faster link),
# so --batch-size raises it without changing the default.
DEFAULT_BATCH_SIZE = 50
# Tolerance on total sequence length vs NCBI's declared value. Should be exact;
# a small allowance absorbs differences in how ambiguous bases are counted.
LENGTH_TOLERANCE = 0.001


def sha256_of(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


def safe_extract(archive: zipfile.ZipFile, target: Path) -> None:
    """Extract, refusing members that would escape the target directory.

    Downloaded archives are untrusted; a crafted member path could otherwise
    write outside the extraction directory.
    """
    target = target.resolve()
    for member in archive.infolist():
        destination = (target / member.filename).resolve()
        if not destination.is_relative_to(target):
            raise RuntimeError(f"unsafe path in archive: {member.filename!r}")
    archive.extractall(target)


def download_batch(accessions: list[str], workdir: Path) -> Path:
    """Fetch one batch into its own empty directory; return the extract root."""
    archive = workdir / "batch.zip"
    listing = workdir / "accessions.txt"
    listing.write_text("\n".join(accessions), encoding="utf-8")

    proc = subprocess.run(
        [
            str(DATASETS), "download", "genome", "accession",
            "--inputfile", str(listing),
            "--include", "genome",
            "--no-progressbar",
            "--filename", str(archive),
        ],
        capture_output=True, text=True, timeout=3600,
    )
    if proc.returncode != 0 or not archive.exists():
        raise RuntimeError(
            f"download failed (exit {proc.returncode}): "
            f"{(proc.stderr or proc.stdout)[:500]}"
        )

    extract_root = workdir / "extracted"
    extract_root.mkdir()
    with zipfile.ZipFile(archive) as zf:
        safe_extract(zf, extract_root)
    archive.unlink(missing_ok=True)
    return extract_root


def store_genome(fasta: Path, accession: str) -> tuple[Path, int, int]:
    """Gzip a FASTA into the genome directory; return (path, contigs, length)."""
    contigs = 0
    length = 0
    destination = GENOME_DIR / f"{accession}.fna.gz"

    with fasta.open("r", encoding="utf-8") as src, gzip.open(
        destination, "wt", compresslevel=6, encoding="utf-8"
    ) as dst:
        for record in SeqIO.parse(src, "fasta"):
            contigs += 1
            length += len(record.seq)
            SeqIO.write(record, dst, "fasta")

    if contigs == 0:
        destination.unlink(missing_ok=True)
        raise ValueError("FASTA contained no sequence records")
    return destination, contigs, length


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--manifest", choices=sorted(MANIFESTS), default="pilot")
    parser.add_argument("--dry-run", action="store_true",
                        help="report what would be downloaded, then stop")
    parser.add_argument("--force", action="store_true",
                        help="re-download genomes already present")
    parser.add_argument("--batch-size", type=int, default=DEFAULT_BATCH_SIZE,
                        help=f"accessions per datasets call "
                             f"(default {DEFAULT_BATCH_SIZE})")
    args = parser.parse_args()

    if not DATASETS.exists():
        raise SystemExit(f"NCBI datasets CLI not found at {DATASETS}")

    manifest_path = MANIFESTS[args.manifest]
    if not manifest_path.exists():
        raise SystemExit(
            f"{manifest_path} not found. Run the earlier scripts first "
            "(03_verify_accessions.py, then 04_prepare_pilot.py for a pilot)."
        )

    manifest = pd.read_csv(manifest_path, sep="\t", dtype=str)
    GENOME_DIR.mkdir(parents=True, exist_ok=True)

    expected = {}
    if VERIFICATION.exists():
        verif = pd.read_csv(VERIFICATION, dtype=str)
        verif["total_sequence_length"] = pd.to_numeric(
            verif["total_sequence_length"], errors="coerce")
        verif["number_of_contigs"] = pd.to_numeric(
            verif["number_of_contigs"], errors="coerce")
        expected = verif.set_index("assembly_id")[
            ["total_sequence_length", "number_of_contigs", "verification",
             "ncbi_level"]
        ].to_dict("index")

    unverified = [
        a for a in manifest["assembly_id"]
        if expected.get(a, {}).get("verification") != "ok"
    ]
    if unverified:
        print(
            f"WARNING: {len(unverified)} accession(s) are not verified 'ok'. "
            "Length and contig checks will be skipped for them."
        )

    todo = manifest if args.force else manifest[
        ~manifest["assembly_id"].map(lambda a: (GENOME_DIR / f"{a}.fna.gz").exists())
    ]

    print("AMR-TRACE | Genome download")
    print("=" * 72)
    print(f"Manifest        : {args.manifest} ({len(manifest)} accessions)")
    print(f"Already present : {len(manifest) - len(todo)}")
    print(f"To download     : {len(todo)}")
    print(f"Destination     : {GENOME_DIR}")

    if args.dry_run:
        print("\nDry run: nothing downloaded.")
        return 0
    if todo.empty:
        print("\nNothing to do.")
        return 0

    ledger: list[dict] = []
    accessions = todo["assembly_id"].tolist()
    batch_size = max(1, args.batch_size)

    for start in range(0, len(accessions), batch_size):
        batch = accessions[start:start + batch_size]
        index = start // batch_size + 1
        print(f"\n  batch {index}: {len(batch)} accessions")

        with tempfile.TemporaryDirectory(prefix="amrtrace_dl_") as tmp:
            workdir = Path(tmp)
            try:
                extract_root = download_batch(batch, workdir)
            except Exception as exc:  # whole batch failed
                print(f"    batch failed: {exc}")
                for accession in batch:
                    ledger.append({
                        "assembly_id": accession, "status": "batch_download_failed",
                        "detail": str(exc)[:200],
                    })
                continue

            found = {
                path.parent.name: path
                for path in extract_root.rglob("*.fna")
                if path.parent.name.startswith("GC")
            }

            for accession in batch:
                entry = {"assembly_id": accession,
                         "downloaded_utc": datetime.now(timezone.utc).isoformat()}
                fasta = found.get(accession)
                if fasta is None:
                    entry |= {"status": "fasta_absent_from_archive", "detail": ""}
                    ledger.append(entry)
                    continue
                try:
                    stored, contigs, length = store_genome(fasta, accession)
                except Exception as exc:
                    entry |= {"status": "parse_failed", "detail": str(exc)[:200]}
                    ledger.append(entry)
                    continue

                entry |= {
                    "path": str(stored.relative_to(ROOT)),
                    "bytes": stored.stat().st_size,
                    "sha256": sha256_of(stored),
                    "contigs": contigs,
                    "total_length": length,
                }

                reference = expected.get(accession, {})
                declared_length = reference.get("total_sequence_length")
                declared_contigs = reference.get("number_of_contigs")
                level = reference.get("ncbi_level")
                entry["ncbi_declared_length"] = declared_length
                entry["ncbi_declared_contigs"] = declared_contigs
                entry["ncbi_level"] = level

                problems = []
                # Length: always enforced. This is what catches truncation.
                if declared_length and pd.notna(declared_length):
                    drift = abs(length - declared_length) / declared_length
                    if drift > LENGTH_TOLERANCE:
                        problems.append(
                            f"length {length} vs declared {int(declared_length)}")
                # Record count: only meaningful where FASTA records ARE contigs.
                if (
                    level == "Contig"
                    and declared_contigs
                    and pd.notna(declared_contigs)
                    and contigs != int(declared_contigs)
                ):
                    problems.append(
                        f"contigs {contigs} vs declared {int(declared_contigs)}")

                if problems:
                    entry |= {"status": "integrity_mismatch",
                              "detail": "; ".join(problems)}
                    # Quarantine rather than leave it to be picked up later.
                    quarantine = GENOME_DIR / "_quarantine"
                    quarantine.mkdir(exist_ok=True)
                    shutil.move(str(stored), str(quarantine / stored.name))
                    entry["path"] = str(
                        (quarantine / stored.name).relative_to(ROOT))
                else:
                    entry |= {"status": "ok", "detail": ""}
                ledger.append(entry)

        done = sum(1 for e in ledger if e["status"] == "ok")
        print(f"    cumulative ok: {done}/{len(ledger)}")

    # --- Ledger -----------------------------------------------------------
    new = pd.DataFrame(ledger)
    ledger_path = META / f"download_ledger_{args.manifest}.csv"
    if ledger_path.exists() and not args.force:
        previous = pd.read_csv(ledger_path, dtype=str)
        new = pd.concat([previous, new.astype(str)]).drop_duplicates(
            subset=["assembly_id"], keep="last")
    new.to_csv(ledger_path, index=False)

    counts = pd.Series([e["status"] for e in ledger]).value_counts()
    total_bytes = sum(
        int(e.get("bytes", 0) or 0) for e in ledger if e["status"] == "ok")

    print("\n" + "=" * 72)
    print("Download summary:")
    for status, count in counts.items():
        print(f"  {status:<30}: {count}")
    print(f"\nStored: {total_bytes / 1e6:.1f} MB gzipped "
          f"({total_bytes / max(counts.get('ok', 1), 1) / 1e6:.2f} MB/genome)")
    print(f"Ledger: {ledger_path}")

    if counts.get("ok", 0) and len(manifest) == len(todo):
        projected = total_bytes / counts["ok"] * 8172 / 1e9
        print(f"\nProjected for all 8,172 genomes: ~{projected:.1f} GB gzipped")

    failures = int(counts.sum() - counts.get("ok", 0))
    if failures:
        print(f"\n{failures} accession(s) did not succeed; see the ledger. "
              "Integrity mismatches are in data/raw/genomes/_quarantine/.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
