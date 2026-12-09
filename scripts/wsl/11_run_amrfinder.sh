#!/usr/bin/env bash
#
# AMR-TRACE | AMRFinderPlus annotation run (milestone M3, part 3)
#
# Annotates a list of genomes with a pinned AMRFinderPlus installation, one
# output file per genome, and records a ledger row per genome describing what
# happened.
#
# DESIGN NOTES
# ------------
# * An empty output is a legitimate result (a genome carrying no AMR
#   determinants) and is kept strictly distinct from a failed run (no file, or
#   a non-zero exit). Conflating the two would silently convert crashes into
#   "no genes found", which is the most dangerous failure mode available here
#   because the result still looks like data and still trains a model.
#
# * Resumable. A genome whose output already exists is skipped unless --force
#   is given. Output files are written to a .part file first and renamed into
#   place within the same directory, so an interrupted run cannot leave a
#   half-written TSV that a later resume would accept as complete.
#
# * Per-genome isolation. Each genome is decompressed into its own temporary
#   directory on the LINUX filesystem, never under /mnt/c. AMRFinderPlus runs
#   BLAST and HMMER, which read the reference database and write temporary
#   files intensively, and doing that across the 9p filesystem boundary is
#   several times slower.
#
# * Failure is recorded, not fatal. One genome that fails must not abandon the
#   rest of the run. The Python driver decides whether the failure count is
#   acceptable.
#
# * Ledger rows are written one file per genome into a Linux temporary
#   directory and concatenated at the end, rather than appended to a shared
#   file. Concurrent appends to a file on the Windows mount do not have the
#   atomicity guarantees they would have on a native Linux filesystem, and a
#   torn ledger row is a silently corrupted audit trail.
#
# Usage:
#   bash 11_run_amrfinder.sh \
#       --env-prefix "$HOME/amrtrace/envs/amrfinder-4.0.23" \
#       --db "$HOME/amrtrace/db/amrfinder/2025-07-16.1" \
#       --genome-list /mnt/c/.../genome_list.tsv \
#       --out-dir /mnt/c/.../data/interim/amrfinder \
#       --organism Escherichia --plus --threads 4 --jobs 3
#
# --genome-list is TAB-separated with no header: accession <TAB> path to the
# gzipped FASTA.

set -euo pipefail

# ---------------------------------------------------------------------------
# Worker mode: annotate exactly one genome. Invoked by xargs from the driver.
# Settings arrive through the environment; only the two per-genome values are
# passed as arguments.
# ---------------------------------------------------------------------------
if [[ "${1:-}" == "--worker" ]]; then
  shift
  accession="${1:?worker needs an accession}"
  genome="${2:?worker needs a genome path}"

  # The accession becomes part of three output paths below. It originates in
  # the AMR Portal's assembly_ID column, read over the network, so it is
  # validated here as well as in scripts/07_run_amrfinder.py -- this script is
  # meant to be driveable directly on the HPC, where that Python check is not
  # in the loop.
  #
  # The NCBI assembly accession shape exactly, matching the Python check. All
  # 8,172 accessions in the cohort satisfy it.
  if [[ ! "$accession" =~ ^GC[AF]_[0-9]{9}\.[0-9]+$ ]]; then
    printf 'ERROR: refusing malformed accession %q (expected e.g. GCA_001284865.1)\n' \
      "$accession" >&2
    exit 1
  fi

  : "${AMRT_ENV:?}" "${AMRT_DB:?}" "${AMRT_OUT:?}" "${AMRT_ANNO:?}" "${AMRT_THREADS:?}" "${AMRT_ROWS:?}"
  export PATH="$AMRT_ENV/bin:$PATH"
  export CONDA_PREFIX="$AMRT_ENV"

  # Per-genome output goes in its own directory, which holds nothing else, so
  # it cannot collide with the run's ledger, parameters or genome list.
  out_tsv="$AMRT_ANNO/$accession.tsv"
  out_log="$AMRT_OUT/logs/$accession.log"
  row="$AMRT_ROWS/$accession.row"
  work="$(mktemp -d)"
  trap 'rm -rf "$work"' EXIT

  write_row() {
    # accession, status, n_hits, seconds, exit_status
    printf '%s\t%s\t%s\t%s\t%s\n' "$accession" "$1" "$2" "$3" "$4" > "$row"
  }

  if [[ ! -s "$genome" ]]; then
    write_row "missing_input" 0 0 0
    exit 0
  fi

  if ! gunzip -c "$genome" > "$work/genome.fna" 2> "$work/gunzip.err"; then
    cp "$work/gunzip.err" "$out_log" 2>/dev/null || true
    write_row "decompress_failed" 0 0 0
    exit 0
  fi

  args=(-n "$work/genome.fna" -d "$AMRT_DB" --threads "$AMRT_THREADS")
  [[ -n "${AMRT_ORGANISM:-}" ]]     && args+=(--organism "$AMRT_ORGANISM")
  [[ "${AMRT_PLUS:-0}" -eq 1 ]]     && args+=(--plus)
  [[ -n "${AMRT_IDENT_MIN:-}" ]]    && args+=(--ident_min "$AMRT_IDENT_MIN")
  [[ -n "${AMRT_COVERAGE_MIN:-}" ]] && args+=(--coverage_min "$AMRT_COVERAGE_MIN")

  started_ms="$(date +%s%3N)"
  if amrfinder "${args[@]}" > "$work/out.tsv" 2> "$work/err.txt"; then
    status=0
  else
    status=$?
  fi
  elapsed_ms=$(( $(date +%s%3N) - started_ms ))
  seconds="$(awk -v ms="$elapsed_ms" 'BEGIN { printf "%.2f", ms / 1000 }')"

  cp "$work/err.txt" "$out_log" 2>/dev/null || true

  if [[ "$status" -ne 0 ]]; then
    write_row "amrfinder_failed" 0 "$seconds" "$status"
    exit 0
  fi

  # A valid output always has the header line. No header means the run
  # produced nothing usable, whatever the exit status claimed.
  if [[ ! -s "$work/out.tsv" ]]; then
    write_row "empty_output_file" 0 "$seconds" 0
    exit 0
  fi

  hits=$(( $(wc -l < "$work/out.tsv") - 1 ))

  # Copy across the filesystem boundary, then rename within the destination
  # directory: the rename is what makes the result appear atomically.
  cp "$work/out.tsv" "$out_tsv.part"
  mv "$out_tsv.part" "$out_tsv"
  write_row "ok" "$hits" "$seconds" 0
  exit 0
fi

# ---------------------------------------------------------------------------
# Driver mode
# ---------------------------------------------------------------------------
ENV_PREFIX=""
DB_PATH=""
GENOME_LIST=""
OUT_DIR=""
ANNOTATION_DIR=""
ORGANISM=""
THREADS=4
JOBS=3
PLUS=0
IDENT_MIN=""
COVERAGE_MIN=""
FORCE=0

die() { printf 'ERROR: %s\n' "$*" >&2; exit 1; }
log() { printf '[run] %s\n' "$*"; }

while [[ $# -gt 0 ]]; do
  case "$1" in
    --env-prefix)   ENV_PREFIX="${2:-}";   shift 2 ;;
    --db)           DB_PATH="${2:-}";      shift 2 ;;
    --genome-list)  GENOME_LIST="${2:-}";  shift 2 ;;
    --out-dir)      OUT_DIR="${2:-}";      shift 2 ;;
    --annotation-dir) ANNOTATION_DIR="${2:-}"; shift 2 ;;
    --organism)     ORGANISM="${2:-}";     shift 2 ;;
    --threads)      THREADS="${2:-}";      shift 2 ;;
    --jobs)         JOBS="${2:-}";         shift 2 ;;
    --ident-min)    IDENT_MIN="${2:-}";    shift 2 ;;
    --coverage-min) COVERAGE_MIN="${2:-}"; shift 2 ;;
    --plus)         PLUS=1;                shift   ;;
    --force)        FORCE=1;               shift   ;;
    *) die "unknown argument: $1" ;;
  esac
done

[[ -n "$ENV_PREFIX"  ]] || die "--env-prefix is required"
[[ -n "$DB_PATH"     ]] || die "--db is required"
[[ -n "$GENOME_LIST" ]] || die "--genome-list is required"
[[ -n "$OUT_DIR"     ]] || die "--out-dir is required"
# Default rather than require, so the script stays usable by hand on the HPC.
[[ -n "$ANNOTATION_DIR" ]] || ANNOTATION_DIR="$OUT_DIR/genomes"
[[ -x "$ENV_PREFIX/bin/amrfinder" ]] || die "no amrfinder at $ENV_PREFIX/bin/amrfinder; run 10_setup_amrfinder.sh first"
[[ -f "$DB_PATH/AMRProt.fa" ]] || die "no database at $DB_PATH; run 10_setup_amrfinder.sh first"
[[ -s "$GENOME_LIST" ]] || die "genome list $GENOME_LIST is missing or empty"
[[ "$THREADS" =~ ^[1-9][0-9]*$ ]] || die "--threads must be a positive integer, got '$THREADS'"
[[ "$JOBS"    =~ ^[1-9][0-9]*$ ]] || die "--jobs must be a positive integer, got '$JOBS'"
if [[ -n "$IDENT_MIN" ]]; then
  [[ "$IDENT_MIN" =~ ^-?[0-9]+(\.[0-9]+)?$ ]] || die "--ident-min must be numeric, got '$IDENT_MIN'"
fi
if [[ -n "$COVERAGE_MIN" ]]; then
  [[ "$COVERAGE_MIN" =~ ^[0-9]+(\.[0-9]+)?$ ]] || die "--coverage-min must be numeric, got '$COVERAGE_MIN'"
fi

mkdir -p "$OUT_DIR" "$OUT_DIR/logs" "$ANNOTATION_DIR"
case "$ANNOTATION_DIR" in
  "$OUT_DIR") die "--annotation-dir must not be the same directory as --out-dir:
       per-genome outputs are kept apart from the run's control files so that
       an accession cannot overwrite the ledger, parameters or genome list." ;;
esac

CORES="$(nproc)"
if (( THREADS * JOBS > CORES )); then
  log "WARNING: --threads $THREADS x --jobs $JOBS = $((THREADS * JOBS)) exceeds $CORES cores; oversubscription will slow the run"
fi

ROWS_DIR="$(mktemp -d)"
WORK_LIST="$(mktemp)"
cleanup() { rm -rf "$ROWS_DIR" "$WORK_LIST"; }
trap cleanup EXIT

total=0
skipped=0
while IFS=$'\t' read -r accession genome || [[ -n "${accession:-}" ]]; do
  [[ -n "${accession:-}" ]] || continue
  total=$((total + 1))
  if [[ "$FORCE" -eq 0 && -s "$ANNOTATION_DIR/$accession.tsv" ]]; then
    skipped=$((skipped + 1))
    continue
  fi
  printf '%s\t%s\n' "$accession" "$genome" >> "$WORK_LIST"
done < "$GENOME_LIST"

queued="$(wc -l < "$WORK_LIST" | tr -d ' ')"
log "genomes in list : $total"
log "already done    : $skipped (use --force to redo)"
log "to annotate     : $queued"
log "parallelism     : $JOBS jobs x $THREADS threads on $CORES cores"

# Record exactly how this run was parameterised, next to its outputs.
{
  printf 'run_utc\t%s\n' "$(date -u +%Y-%m-%dT%H:%M:%SZ)"
  printf 'amrfinder\t%s\n' "$("$ENV_PREFIX/bin/amrfinder" --version 2>&1 | tr -d '\r' | sed -n '1p')"
  printf 'database\t%s\n' "$(basename "$DB_PATH")"
  printf 'organism\t%s\n' "${ORGANISM:-none}"
  printf 'plus\t%s\n' "$PLUS"
  printf 'threads\t%s\n' "$THREADS"
  printf 'jobs\t%s\n' "$JOBS"
  printf 'ident_min\t%s\n' "${IDENT_MIN:-default}"
  printf 'coverage_min\t%s\n' "${COVERAGE_MIN:-default}"
  printf 'annotation_dir\t%s\n' "$ANNOTATION_DIR"
  printf 'genomes_in_list\t%s\n' "$total"
  printf 'queued_this_run\t%s\n' "$queued"
} > "$OUT_DIR/run_parameters.tsv"

if [[ "$queued" -gt 0 ]]; then
  export AMRT_ENV="$ENV_PREFIX"
  export AMRT_DB="$DB_PATH"
  export AMRT_OUT="$OUT_DIR"
  export AMRT_ANNO="$ANNOTATION_DIR"
  export AMRT_THREADS="$THREADS"
  export AMRT_ORGANISM="$ORGANISM"
  export AMRT_PLUS="$PLUS"
  export AMRT_IDENT_MIN="$IDENT_MIN"
  export AMRT_COVERAGE_MIN="$COVERAGE_MIN"
  export AMRT_ROWS="$ROWS_DIR"

  SELF="$(readlink -f "$0")"
  started_all="$(date +%s)"
  # NUL-delimited so a path containing a space cannot be split into two
  # arguments. -n 2 hands each worker one accession and one path.
  tr '\t\n' '\0\0' < "$WORK_LIST" \
    | xargs -0 -r -P "$JOBS" -n 2 bash "$SELF" --worker
  wall=$(( $(date +%s) - started_all ))
  log "annotation wall time: ${wall} s"
  if (( queued > 0 )); then
    log "throughput: $(awk -v w="$wall" -v n="$queued" 'BEGIN { printf "%.2f", w / n }') s/genome"
  fi
fi

# Ledger: header once, then one row per genome attempted in this invocation.
LEDGER="$OUT_DIR/run_ledger.tsv"
[[ -f "$LEDGER" ]] || printf 'assembly_id\tstatus\tn_hits\tseconds\texit_status\n' > "$LEDGER"
if compgen -G "$ROWS_DIR/*.row" > /dev/null; then
  cat "$ROWS_DIR"/*.row | sort >> "$LEDGER"
fi

ok="$(awk -F'\t' 'NR > 1 && $2 == "ok"' "$LEDGER" | wc -l | tr -d ' ')"
bad="$(awk -F'\t' 'NR > 1 && $2 != "ok"' "$LEDGER" | wc -l | tr -d ' ')"
log "ledger: $ok ok, $bad not ok -> $LEDGER"
if (( bad > 0 )); then
  log "not ok:"
  awk -F'\t' 'NR > 1 && $2 != "ok" { printf "  %s  %s (exit %s)\n", $1, $2, $5 }' "$LEDGER" >&2
fi
log "done"
