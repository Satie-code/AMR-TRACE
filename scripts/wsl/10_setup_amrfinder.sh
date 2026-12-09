#!/usr/bin/env bash
#
# AMR-TRACE | AMRFinderPlus installation, pinned (milestone M3, part 1)
#
# Installs a specific AMRFinderPlus version and a specific reference database
# version into a self-contained directory tree, then writes a lock file
# describing what was ACTUALLY installed.
#
# The distinction matters. configs/amrfinder.yaml declares the versions we
# intend to use; the lock file records the versions present on disk. The
# Python driver compares the two and refuses to continue if they differ. A
# pipeline that declares a pinned version but silently runs another one
# produces results nobody can reproduce, and the failure is invisible in the
# output.
#
# Nothing is installed system-wide, no package manager is touched and no
# shell profile is modified. Everything lives under --wsl-root and can be
# removed with a single rm -rf.
#
# This script is Linux-only by design: AMRFinderPlus, and later Mash and
# PopPUNK, have no Windows builds. It is written to run unchanged on the
# future HPC environment, which is why it takes arguments rather than
# reading the YAML config.
#
# Usage:
#   bash 10_setup_amrfinder.sh \
#       --amrfinder-version 4.0.23 \
#       --db-major 4.0 \
#       --db-version 2025-07-16.1 \
#       --wsl-root "$HOME/amrtrace" \
#       --lock-out /path/to/configs/amrfinder_versions.lock.json
#
# Add --force to rebuild an existing environment from scratch.

set -euo pipefail

NCBI_DB_BASE="https://ftp.ncbi.nlm.nih.gov/pathogen/Antimicrobial_resistance/AMRFinderPlus/database"

AMRFINDER_VERSION=""
DB_MAJOR=""
DB_VERSION=""
WSL_ROOT=""
LOCK_OUT=""
MICROMAMBA_URL=""
MICROMAMBA_SHA256_EXPECTED=""
FORCE=0
CHANNELS=(conda-forge bioconda)

die() { printf 'ERROR: %s\n' "$*" >&2; exit 1; }
log() { printf '[setup] %s\n' "$*"; }

while [[ $# -gt 0 ]]; do
  case "$1" in
    --amrfinder-version) AMRFINDER_VERSION="${2:-}"; shift 2 ;;
    --db-major)          DB_MAJOR="${2:-}";          shift 2 ;;
    --db-version)        DB_VERSION="${2:-}";        shift 2 ;;
    --wsl-root)          WSL_ROOT="${2:-}";          shift 2 ;;
    --lock-out)          LOCK_OUT="${2:-}";          shift 2 ;;
    --installer-url)     MICROMAMBA_URL="${2:-}";    shift 2 ;;
    --installer-sha256)  MICROMAMBA_SHA256_EXPECTED="${2:-}"; shift 2 ;;
    --force)             FORCE=1;                    shift   ;;
    *) die "unknown argument: $1" ;;
  esac
done

[[ -n "$AMRFINDER_VERSION" ]] || die "--amrfinder-version is required"
[[ -n "$DB_MAJOR"          ]] || die "--db-major is required"
[[ -n "$DB_VERSION"        ]] || die "--db-version is required"
[[ -n "$WSL_ROOT"          ]] || die "--wsl-root is required"
[[ -n "$LOCK_OUT"          ]] || die "--lock-out is required"
[[ -n "$MICROMAMBA_URL"    ]] || die "--installer-url is required (pin it; do not use a 'latest' URL)"
[[ -n "$MICROMAMBA_SHA256_EXPECTED" ]] || die "--installer-sha256 is required"
[[ "$MICROMAMBA_SHA256_EXPECTED" =~ ^[0-9a-f]{64}$ ]] \
  || die "--installer-sha256 must be 64 lowercase hex characters"
case "$MICROMAMBA_URL" in
  https://*) : ;;
  *) die "--installer-url must be https, got '$MICROMAMBA_URL'" ;;
esac

# Reject anything that is not a plain version string. These values are
# interpolated into a URL and a package specification.
[[ "$AMRFINDER_VERSION" =~ ^[0-9]+\.[0-9]+\.[0-9]+$ ]] \
  || die "--amrfinder-version must look like 4.0.23, got '$AMRFINDER_VERSION'"
[[ "$DB_MAJOR" =~ ^[0-9]+\.[0-9]+$ ]] \
  || die "--db-major must look like 4.0, got '$DB_MAJOR'"
[[ "$DB_VERSION" =~ ^20[0-9]{2}-[0-9]{2}-[0-9]{2}\.[0-9]+$ ]] \
  || die "--db-version must look like 2025-07-16.1, got '$DB_VERSION'"

WSL_ROOT="${WSL_ROOT/#\~/$HOME}"
BIN_DIR="$WSL_ROOT/bin"
ENV_PREFIX="$WSL_ROOT/envs/amrfinder-$AMRFINDER_VERSION"
DB_ROOT="$WSL_ROOT/db/amrfinder"
MAMBA_ROOT="$WSL_ROOT/mamba"
MICROMAMBA="$BIN_DIR/micromamba"

case "$WSL_ROOT" in
  /mnt/*) die "--wsl-root is on the Windows filesystem ($WSL_ROOT).
       Install on the Linux filesystem instead: BLAST and HMMER read the
       reference database thousands of times per genome and the 9p
       filesystem boundary makes that unusably slow." ;;
esac

mkdir -p "$BIN_DIR" "$WSL_ROOT/envs" "$DB_ROOT" "$MAMBA_ROOT"

# ---------------------------------------------------------------------------
# 1. micromamba
# ---------------------------------------------------------------------------
# A single 19 MB static binary, rather than a full Miniforge/Anaconda
# installer. It is a package manager only: it writes to $MAMBA_ROOT and the
# environment prefix, and nowhere else.
verify_micromamba() {
  # Checked BEFORE the file is made executable, so a tampered or truncated
  # download is never run.
  local path="$1" actual
  actual="$(sha256sum "$path" | cut -d' ' -f1)"
  if [[ "$actual" != "$MICROMAMBA_SHA256_EXPECTED" ]]; then
    rm -f "$path"
    die "micromamba checksum mismatch -- the download was NOT executed.
       expected $MICROMAMBA_SHA256_EXPECTED
       actual   $actual
       source   $MICROMAMBA_URL
       Either the pinned artefact changed or the download is corrupt. Do not
       work around this by removing the check."
  fi
}

if [[ ! -x "$MICROMAMBA" || "$FORCE" -eq 1 ]]; then
  log "downloading micromamba (pinned)"
  rm -f "$MICROMAMBA.part"
  curl -fsSL --retry 5 --retry-delay 3 --max-time 600 \
       -o "$MICROMAMBA.part" "$MICROMAMBA_URL"
  verify_micromamba "$MICROMAMBA.part"
  log "micromamba checksum matches the pin"
  chmod +x "$MICROMAMBA.part"
  mv "$MICROMAMBA.part" "$MICROMAMBA"
else
  # An existing binary is verified too: reuse must not be a way to keep an
  # unverified installer around indefinitely.
  verify_micromamba "$MICROMAMBA"
  log "micromamba already present and matches the pin, reusing"
fi

export MAMBA_ROOT_PREFIX="$MAMBA_ROOT"
MICROMAMBA_VERSION="$("$MICROMAMBA" --version 2>/dev/null | sed -n '1p')"
MICROMAMBA_SHA256="$MICROMAMBA_SHA256_EXPECTED"
log "micromamba $MICROMAMBA_VERSION"

# ---------------------------------------------------------------------------
# 2. pinned AMRFinderPlus environment
# ---------------------------------------------------------------------------
CHANNEL_ARGS=()
for c in "${CHANNELS[@]}"; do CHANNEL_ARGS+=(-c "$c"); done

if [[ "$FORCE" -eq 1 && -d "$ENV_PREFIX" ]]; then
  log "removing existing environment (--force)"
  rm -rf "$ENV_PREFIX"
fi

if [[ ! -x "$ENV_PREFIX/bin/amrfinder" ]]; then
  log "creating environment: ncbi-amrfinderplus=$AMRFINDER_VERSION"
  "$MICROMAMBA" create -y -p "$ENV_PREFIX" \
      "${CHANNEL_ARGS[@]}" --channel-priority strict \
      "ncbi-amrfinderplus==$AMRFINDER_VERSION"
else
  log "environment already present, reusing"
fi

[[ -x "$ENV_PREFIX/bin/amrfinder" ]] || die "amrfinder was not installed at $ENV_PREFIX/bin/amrfinder"

export PATH="$ENV_PREFIX/bin:$PATH"
# The bioconda build of amrfinder looks for $CONDA_PREFIX to locate its
# bundled data directory and, when it is unset, warns and falls back to a
# hard-coded path. We always pass -d explicitly so the fallback is never
# used, but leaving the variable unset means every log line carries a
# warning about a database path we are not using -- which is exactly the
# kind of noise that hides a real problem later.
export CONDA_PREFIX="$ENV_PREFIX"

# amrfinder --version prints the bare version string.
OBSERVED_TOOL="$(amrfinder --version 2>&1 | tr -d '\r' | head -1)"
log "amrfinder reports version: $OBSERVED_TOOL"
[[ "$OBSERVED_TOOL" == "$AMRFINDER_VERSION" ]] \
  || die "installed AMRFinderPlus is '$OBSERVED_TOOL', expected '$AMRFINDER_VERSION'"

# Captured to a variable first, then matched. Piping a long help text
# straight into `grep -m1` under `set -o pipefail` risks the same SIGPIPE
# failure as the smoke-test slice did.
BLAST_RAW="$(blastp -version 2>/dev/null || true)"
HMMER_RAW="$(hmmsearch -h 2>/dev/null || true)"
BLAST_VERSION="$(printf '%s\n' "$BLAST_RAW" | sed -n '1p')"
HMMER_VERSION="$(printf '%s\n' "$HMMER_RAW" | sed -n 's/^\(# HMMER [0-9.]*\).*/\1/p' | sed -n '1p')"
[[ -n "$BLAST_VERSION" ]] || BLAST_VERSION="not found"
[[ -n "$HMMER_VERSION" ]] || HMMER_VERSION="not found"
log "dependency: $BLAST_VERSION"
log "dependency: $HMMER_VERSION"

# ---------------------------------------------------------------------------
# 3. pinned reference database
# ---------------------------------------------------------------------------
# amrfinder_update fetches the newest database COMPATIBLE WITH THE INSTALLED
# TOOL, not the newest in existence. With 4.0.23 it reports that 2026-10-29.1
# exists but needs software 4.2, and installs 2025-07-16.1 instead -- which is
# the version we pinned. That is the mechanism that makes this pin hold.
#
# "Should land on the right version" is not verification, though, so the
# result is checked below and a mismatch triggers an explicit pinned
# download. amrfinder_update lays the database out as <db-root>/<version>/
# with a `latest` symlink; it does not nest it under the major version.
TARGET_DB="$DB_ROOT/$DB_VERSION"

db_observed() {
  if [[ -L "$DB_ROOT/latest" ]]; then
    basename "$(readlink -f "$DB_ROOT/latest")"
  else
    echo ""
  fi
}

if [[ -f "$TARGET_DB/AMRProt.fa" && "$FORCE" -eq 0 ]]; then
  log "pinned database already present, reusing"
else
  log "running amrfinder_update"
  if ! amrfinder_update --database "$DB_ROOT" 2>&1 | sed 's/^/[update] /'; then
    log "amrfinder_update failed; will try the pinned download"
  fi
fi

OBSERVED_DB="$(db_observed)"

if [[ "$OBSERVED_DB" != "$DB_VERSION" ]]; then
  log "amrfinder_update gave database '$OBSERVED_DB', pin is '$DB_VERSION' -- downloading the pinned version explicitly"
  mkdir -p "$TARGET_DB"
  # One directory only: --no-parent does not ascend, --level=1 does not
  # descend, --no-directories flattens into the target. The per-year allele
  # count subdirectories are not needed by amrfinder.
  wget --quiet --show-progress --no-parent --no-host-directories \
       --recursive --level=1 --no-directories \
       --retry-connrefused --tries=5 --timeout=120 \
       --directory-prefix="$TARGET_DB" \
       "$NCBI_DB_BASE/$DB_MAJOR/$DB_VERSION/" \
    || die "could not download the pinned database from $NCBI_DB_BASE/$DB_MAJOR/$DB_VERSION/"
  rm -f "$TARGET_DB"/index.html*
  [[ -f "$TARGET_DB/AMRProt.fa" ]] || die "pinned database download is missing AMRProt.fa"
  log "indexing the pinned database"
  amrfinder_index "$TARGET_DB" 2>&1 | sed 's/^/[index] /'
  ln -sfn "$TARGET_DB" "$DB_ROOT/latest"
  OBSERVED_DB="$(db_observed)"
fi

[[ "$OBSERVED_DB" == "$DB_VERSION" ]] \
  || die "database on disk is '$OBSERVED_DB', expected '$DB_VERSION'"

DB_PATH="$(readlink -f "$DB_ROOT/latest")"
log "database: $DB_PATH"

# Confirm the organism-specific point-mutation reference we rely on is there.
[[ -f "$DB_PATH/AMR_DNA-Escherichia.fa" ]] \
  || die "database is missing AMR_DNA-Escherichia.fa, so point mutations could not be called"

DB_FORMAT="$(cat "$DB_PATH/database_format_version.txt" 2>/dev/null | tr -d '\r\n' || echo 'unknown')"

# A smoke test is worth more than a version string: prove the installation
# can actually call AMR genes before declaring success.
#
# The input is built from the database's own reference CDS file, so the test
# is self-contained and needs no downloaded genome. It must be built
# deliberately, though: AMR_CDS.fa begins with a long run of stx (Shiga
# toxin) records, which are VIRULENCE elements and are correctly suppressed
# unless --plus is given. A naive "first N records" slice therefore yields
# zero hits from a perfectly healthy installation -- which is what the first
# version of this check did, reporting a false failure.
#
# Selecting tet, sul and blaTEM records instead exercises the path we
# actually depend on: element_type AMR, which is what becomes a feature.
log "smoke test"
SMOKE_DIR="$(mktemp -d)"
trap 'rm -rf "$SMOKE_DIR"' EXIT
# One awk, not two piped together: a downstream `exit` closes the pipe, the
# upstream process takes SIGPIPE, and `set -o pipefail` turns that into a
# fatal status 141 even though the slice was built correctly.
awk '
  /^>/ {
    keep = ($0 ~ /\|tet\(|\|sul[0-9]|\|blaTEM/)
    if (keep) { n++; if (n > 60) exit }
  }
  keep { print }
' "$DB_PATH/AMR_CDS.fa" > "$SMOKE_DIR/smoke.fna"

SMOKE_INPUT="$(grep -c '^>' "$SMOKE_DIR/smoke.fna" || true)"
[[ "$SMOKE_INPUT" -gt 0 ]] \
  || die "could not build a smoke-test input from $DB_PATH/AMR_CDS.fa"

# No --organism: these are reference CDS, not an E. coli genome, so
# organism-specific point-mutation calling does not apply here.
if ! amrfinder -n "$SMOKE_DIR/smoke.fna" -d "$DB_PATH" \
      --threads 2 > "$SMOKE_DIR/smoke.tsv" 2> "$SMOKE_DIR/smoke.err"; then
  sed 's/^/[smoke] /' "$SMOKE_DIR/smoke.err" >&2
  die "smoke test failed: the installation cannot annotate a FASTA"
fi

# Column 9 is Type; only element_type AMR counts.
SMOKE_HITS="$(awk -F'\t' 'NR > 1 && $9 == "AMR"' "$SMOKE_DIR/smoke.tsv" | wc -l)"
log "smoke test: $SMOKE_INPUT reference AMR CDS in, $SMOKE_HITS AMR calls out"
[[ "$SMOKE_HITS" -gt 0 ]] || die "smoke test found no AMR genes in curated AMR reference CDS,
       so this installation cannot be trusted to annotate genomes.
       See $SMOKE_DIR/smoke.err (removed on exit; re-run to inspect)."

# ---------------------------------------------------------------------------
# 4. lock file
# ---------------------------------------------------------------------------
# micromamba 2.x returns {"log_history": [...], "packages": [...]}; older
# versions returned a bare list. Both are accepted, and a shape this does
# not recognise yields an empty list rather than killing the install -- the
# package inventory is provenance, not a correctness requirement.
#
# Written to a file rather than captured into a shell variable, because the
# lock-file writer below reads it with json.load instead of having it pasted
# into its source text.
PKG_JSON="$SMOKE_DIR/packages.json"
"$MICROMAMBA" list -p "$ENV_PREFIX" --json 2>/dev/null \
  | python3 -c '
import json, sys
keep = {"ncbi-amrfinderplus", "blast", "hmmer", "libcurl", "curl", "perl"}
try:
    loaded = json.load(sys.stdin)
    packages = loaded["packages"] if isinstance(loaded, dict) else loaded
    out = [
        {
            "name": p["name"],
            "version": p["version"],
            "build": p.get("build_string", p.get("build", "")),
            "channel": p.get("channel", ""),
            "sha256": p.get("sha256", ""),
        }
        for p in packages
        if isinstance(p, dict) and p.get("name") in keep
    ]
    print(json.dumps(sorted(out, key=lambda p: p["name"])))
except Exception as exc:
    print("[]")
    print(f"could not parse micromamba inventory: {exc}", file=sys.stderr)
' > "$PKG_JSON" || echo "[]" > "$PKG_JSON"

mkdir -p "$(dirname "$LOCK_OUT")"

# The heredoc delimiter is QUOTED, so bash expands nothing inside it and the
# Python below is exactly what is written here. Every observed value reaches
# Python through the environment instead.
#
# This is not hypothetical tidiness. These values are the output of other
# programs -- `blastp -version`, `hmmsearch -h`, a database format file. A
# single quote, backslash or newline in any of them would previously have
# either crashed the lock-file write or, worse, produced a syntactically
# valid lock file with the wrong contents. The lock file is this project's
# record of what produced every annotation, so a quietly wrong one is the
# most expensive kind of defect available here.
LOCK_OUT="$LOCK_OUT" \
OBSERVED_TOOL="$OBSERVED_TOOL" \
ENV_PREFIX="$ENV_PREFIX" \
OBSERVED_DB="$OBSERVED_DB" \
DB_MAJOR="$DB_MAJOR" \
DB_PATH="$DB_PATH" \
DB_FORMAT="$DB_FORMAT" \
DB_SOURCE="$NCBI_DB_BASE/$DB_MAJOR/$OBSERVED_DB/" \
BLAST_VERSION="$BLAST_VERSION" \
HMMER_VERSION="$HMMER_VERSION" \
PKG_JSON="$PKG_JSON" \
MICROMAMBA_VERSION="$MICROMAMBA_VERSION" \
MICROMAMBA_SHA256="$MICROMAMBA_SHA256" \
MICROMAMBA_URL="$MICROMAMBA_URL" \
SMOKE_INPUT="$SMOKE_INPUT" \
SMOKE_HITS="$SMOKE_HITS" \
python3 - <<'PYEOF'
import json, os, platform
from datetime import datetime, timezone

env = os.environ


def distribution() -> str:
    try:
        with open("/etc/os-release", encoding="utf-8") as handle:
            for line in handle:
                if line.startswith("PRETTY_NAME="):
                    return line.split("=", 1)[1].strip().strip('"')
    except OSError:
        pass
    return "unknown"


try:
    with open(env["PKG_JSON"], encoding="utf-8") as handle:
        packages = json.load(handle)
except Exception:
    packages = []

lock = {
    "_comment": (
        "Machine-written record of what is installed. Compared against "
        "configs/amrfinder.yaml by scripts/06_setup_amrfinder.py. "
        "Do not edit by hand."
    ),
    "written_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
    "platform": {
        "system": platform.system(),
        "release": platform.release(),
        "machine": platform.machine(),
        "distribution": distribution(),
    },
    "amrfinder": {
        "version": env["OBSERVED_TOOL"],
        "env_prefix": env["ENV_PREFIX"],
        "executable": env["ENV_PREFIX"] + "/bin/amrfinder",
    },
    "database": {
        "version": env["OBSERVED_DB"],
        "major": env["DB_MAJOR"],
        "path": env["DB_PATH"],
        "format_version": env["DB_FORMAT"],
        "source": env["DB_SOURCE"],
    },
    "dependencies": {
        "blast": env["BLAST_VERSION"],
        "hmmer": env["HMMER_VERSION"],
        "packages": packages,
    },
    "installer": {
        "micromamba_version": env["MICROMAMBA_VERSION"],
        "micromamba_sha256": env["MICROMAMBA_SHA256"],
        "micromamba_source": env["MICROMAMBA_URL"],
        "micromamba_sha256_verified_before_execution": True,
    },
    "smoke_test": {
        "reference_cds_in": int(env["SMOKE_INPUT"]),
        "hits_on_amr_cds_subset": int(env["SMOKE_HITS"]),
    },
}
with open(env["LOCK_OUT"], "w", encoding="utf-8", newline="\n") as handle:
    json.dump(lock, handle, indent=2, sort_keys=False)
    handle.write("\n")
print("[setup] wrote " + env["LOCK_OUT"])
PYEOF

log "done"
log "  environment : $ENV_PREFIX"
log "  database    : $DB_PATH"
log "  lock file   : $LOCK_OUT"
