#!/usr/bin/env bash
#
# AMR-TRACE | M5: PopPUNK clustering, for comparison against the mash route
#
# PopPUNK separates core from accessory distance and clusters on the joint
# distribution, where mash gives a single whole-genome distance. configs/
# lineage.yaml registered it as a candidate because that separation would
# matter if accessory (plasmid) content were contaminating the distance --
# criterion C1. This script produces the comparison either way.
#
# Determinism: --fit-model dbscan is used rather than bgmm. BGMM fits a
# Gaussian mixture whose EM start depends on a random seed, so two runs can
# land on different models; DBSCAN's assignment is a deterministic function of
# its parameters given the same distances. C3 requires reproducibility, and a
# method that needs a lucky seed does not meet it.
#
# Usage:
#   bash 15_poppunk_cluster.sh --env-prefix ~/amrtrace/envs/lineage-v1 \
#       --genome-list /tmp/list.tsv --out-dir /tmp/pp --threads 4

set -euo pipefail

ENV_PREFIX=""
GENOME_LIST=""
OUT_DIR=""
THREADS="4"
SKETCH_MIN="13"
SKETCH_MAX="29"

die() { printf 'ERROR: %s\n' "$*" >&2; exit 1; }
log() { printf '[poppunk] %s\n' "$*"; }

while [[ $# -gt 0 ]]; do
  case "$1" in
    --env-prefix)  ENV_PREFIX="${2:-}";  shift 2 ;;
    --genome-list) GENOME_LIST="${2:-}"; shift 2 ;;
    --out-dir)     OUT_DIR="${2:-}";     shift 2 ;;
    --threads)     THREADS="${2:-}";     shift 2 ;;
    *) die "unknown argument: $1" ;;
  esac
done

[[ -n "$ENV_PREFIX"  ]] || die "--env-prefix is required"
[[ -n "$GENOME_LIST" ]] || die "--genome-list is required"
[[ -n "$OUT_DIR"     ]] || die "--out-dir is required"
ENV_PREFIX="${ENV_PREFIX/#\~/$HOME}"
[[ "$THREADS" =~ ^[0-9]{1,3}$ ]] || die "--threads must be an integer"

# Same reason as the sketch script: scripts in this environment resolve their
# interpreter through PATH.
export CONDA_PREFIX="$ENV_PREFIX"
export PATH="$ENV_PREFIX/bin:$PATH"

POPPUNK="$ENV_PREFIX/bin/poppunk"
[[ -x "$POPPUNK" ]] || die "poppunk not found at $POPPUNK"
[[ -s "$GENOME_LIST" ]] || die "genome list missing or empty: $GENOME_LIST"

rm -rf "$OUT_DIR"
mkdir -p "$OUT_DIR"
DB="$OUT_DIR/db"

log "creating the sketch database (k $SKETCH_MIN-$SKETCH_MAX)"
"$POPPUNK" --create-db --r-files "$GENOME_LIST" --output "$DB" \
  --threads "$THREADS" --min-k "$SKETCH_MIN" --max-k "$SKETCH_MAX" \
  > "$OUT_DIR/create_db.log" 2>&1 \
  || { tail -25 "$OUT_DIR/create_db.log" >&2; die "--create-db failed"; }

log "fitting the model (dbscan, deterministic given its parameters)"
"$POPPUNK" --fit-model dbscan --ref-db "$DB" --output "$OUT_DIR/fit" \
  --threads "$THREADS" \
  > "$OUT_DIR/fit_model.log" 2>&1 \
  || { tail -25 "$OUT_DIR/fit_model.log" >&2; die "--fit-model failed"; }

CLUSTERS="$(find "$OUT_DIR/fit" -name '*_clusters.csv' -print -quit)"
[[ -n "$CLUSTERS" && -s "$CLUSTERS" ]] || die "PopPUNK produced no cluster table"
cp "$CLUSTERS" "$OUT_DIR/poppunk_clusters.csv"

N_ROWS="$(( $(wc -l < "$OUT_DIR/poppunk_clusters.csv") - 1 ))"
N_CLUSTERS="$(tail -n +2 "$OUT_DIR/poppunk_clusters.csv" | cut -d, -f2 | sort -u | wc -l)"
log "assigned $N_ROWS genome(s) into $N_CLUSTERS cluster(s)"

{
  printf 'parameter\tvalue\n'
  printf 'poppunk_version\t%s\n' "$("$POPPUNK" --version 2>&1 | head -1 | tr -d '\r')"
  printf 'fit_model\tdbscan\n'
  printf 'min_k\t%s\n' "$SKETCH_MIN"
  printf 'max_k\t%s\n' "$SKETCH_MAX"
  printf 'genomes\t%s\n' "$N_ROWS"
  printf 'clusters\t%s\n' "$N_CLUSTERS"
  printf 'generated_utc\t%s\n' "$(date -u +%Y-%m-%dT%H:%M:%SZ)"
} > "$OUT_DIR/run_parameters.tsv"

log "done -> $OUT_DIR/poppunk_clusters.csv"
