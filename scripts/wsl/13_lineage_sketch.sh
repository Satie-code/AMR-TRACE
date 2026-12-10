#!/usr/bin/env bash
#
# AMR-TRACE | M5: mash sketches, all-pairs distances and MLST for a genome list
#
# Produces the raw material the method evaluation needs. Deliberately does no
# clustering and makes no decisions: it sketches, measures and types, and
# everything interpretive happens in Python where it can be tested.
#
# Reads a TSV of "accession<TAB>/path/to/genome.fna.gz" and writes:
#   <out-dir>/sketches.msh        combined mash sketch of every genome
#   <out-dir>/mash_triangle.txt   PHYLIP lower triangle: a genome count, then
#                                 one line per genome -- its path followed by
#                                 its distances to the genomes above it
#   <out-dir>/mlst.tsv            mlst calls, one row per genome
#   <out-dir>/run_parameters.tsv  what actually ran
#
# Usage:
#   bash 13_lineage_sketch.sh --env-prefix ~/amrtrace/envs/lineage-v1 \
#       --genome-list /tmp/list.tsv --out-dir /tmp/out \
#       --sketch-size 10000 --kmer 21 --threads 4 #       --mlst-jobs 6 --mlst-chunk 100

set -euo pipefail

ENV_PREFIX=""
GENOME_LIST=""
OUT_DIR=""
SKETCH_SIZE=""
KMER=""
THREADS="4"
SCHEME=""
# mlst walks its inputs serially, so concurrency comes from running several
# invocations. Each uses --threads 1 to keep the total bounded.
MLST_JOBS="4"
MLST_CHUNK="100"

die() { printf 'ERROR: %s\n' "$*" >&2; exit 1; }
log() { printf '[lineage] %s\n' "$*"; }

while [[ $# -gt 0 ]]; do
  case "$1" in
    --env-prefix)  ENV_PREFIX="${2:-}";  shift 2 ;;
    --genome-list) GENOME_LIST="${2:-}"; shift 2 ;;
    --out-dir)     OUT_DIR="${2:-}";     shift 2 ;;
    --sketch-size) SKETCH_SIZE="${2:-}"; shift 2 ;;
    --kmer)        KMER="${2:-}";        shift 2 ;;
    --threads)     THREADS="${2:-}";     shift 2 ;;
    --scheme)      SCHEME="${2:-}";      shift 2 ;;
    --mlst-jobs)   MLST_JOBS="${2:-}";   shift 2 ;;
    --mlst-chunk)  MLST_CHUNK="${2:-}";  shift 2 ;;
    *) die "unknown argument: $1" ;;
  esac
done

[[ -n "$ENV_PREFIX"  ]] || die "--env-prefix is required"
[[ -n "$GENOME_LIST" ]] || die "--genome-list is required"
[[ -n "$OUT_DIR"     ]] || die "--out-dir is required"
[[ -n "$SKETCH_SIZE" ]] || die "--sketch-size is required"
[[ -n "$KMER"        ]] || die "--kmer is required"

ENV_PREFIX="${ENV_PREFIX/#\~/$HOME}"
[[ "$SKETCH_SIZE" =~ ^[0-9]{2,7}$ ]] || die "--sketch-size must be a plain integer"
[[ "$KMER"        =~ ^[0-9]{1,2}$ ]] || die "--kmer must be a plain integer"
[[ "$THREADS"     =~ ^[0-9]{1,3}$ ]] || die "--threads must be a plain integer"
[[ -z "$SCHEME" || "$SCHEME" =~ ^[A-Za-z0-9_]{1,32}$ ]] || die "--scheme is not a plain name"

# The environment's bin must be on PATH, not merely used for absolute paths.
# mlst begins "#!/usr/bin/env perl", which resolves against the CALLER's PATH:
# invoked by absolute path alone it finds the system Perl, whose @INC lacks the
# modules the conda package installed, and dies in a BEGIN block. The same
# applies to any script-based tool in the environment, so this is set once here
# rather than worked around per command.
export CONDA_PREFIX="$ENV_PREFIX"
export PATH="$ENV_PREFIX/bin:$PATH"

MASH="$ENV_PREFIX/bin/mash"
MLST="$ENV_PREFIX/bin/mlst"
[[ -x "$MASH" ]] || die "mash not found at $MASH; run scripts/12_setup_lineage.py"
[[ -x "$MLST" ]] || die "mlst not found at $MLST; run scripts/12_setup_lineage.py"
[[ -s "$GENOME_LIST" ]] || die "genome list is empty or missing: $GENOME_LIST"

mkdir -p "$OUT_DIR"

# ---------------------------------------------------------------------------
# Validate the list before anything expensive
# ---------------------------------------------------------------------------
# Accessions become filenames and mash sketch IDs. Same NCBI shape required as
# scripts/07_run_amrfinder.py, for the same reason.
INPUT_FILES="$OUT_DIR/.inputs.txt"
: > "$INPUT_FILES"
n=0
while IFS=$'\t' read -r accession path _rest; do
  [[ -z "${accession:-}" ]] && continue
  [[ "$accession" =~ ^GC[AF]_[0-9]{9}\.[0-9]+$ ]] \
    || die "refusing malformed accession $(printf '%q' "$accession")"
  [[ -s "$path" ]] || die "genome file missing or empty for $accession: $path"
  printf '%s\n' "$path" >> "$INPUT_FILES"
  n=$((n + 1))
done < "$GENOME_LIST"
[[ "$n" -gt 1 ]] || die "need at least two genomes to compute distances, got $n"
log "genomes: $n"

# ---------------------------------------------------------------------------
# Sketch
# ---------------------------------------------------------------------------
# One combined sketch rather than per-genome files: mash dist against a single
# multi-sketch is both faster and avoids any ordering dependence in the output.
#
# -r is NOT used: these are assemblies, not read sets. Telling mash they are
# reads would enable the coverage model and a minimum-copy filter, which on an
# assembly would discard genuine single-copy k-mers -- most of the genome.
log "sketching (s=$SKETCH_SIZE, k=$KMER)"
"$MASH" sketch -p "$THREADS" -s "$SKETCH_SIZE" -k "$KMER" \
  -o "$OUT_DIR/sketches" -l "$INPUT_FILES" 2>&1 | tail -2

[[ -s "$OUT_DIR/sketches.msh" ]] || die "mash produced no sketch file"

# ---------------------------------------------------------------------------
# All-pairs distances
# ---------------------------------------------------------------------------
# `mash triangle`, not `mash dist`. dist writes one line per ORDERED pair with
# both absolute paths repeated on every line: 1.5 MB for the 95-genome pilot,
# but 66,781,584 lines and about 11 GB for the 8,172-genome cohort -- to carry
# 0.27 GB of numbers. triangle writes each name once followed by its distances
# to the genomes above it, which is 382 MB for the same content.
#
# This is an encoding change, not a method change: on the pilot sketches the
# two agree to a maximum absolute difference of exactly 0.0, so the published
# pilot numbers are unaffected.
log "computing pairwise distances (lower triangle)"
"$MASH" triangle -p "$THREADS" "$OUT_DIR/sketches.msh" \
  > "$OUT_DIR/mash_triangle.txt"

TRI_ROWS="$(wc -l < "$OUT_DIR/mash_triangle.txt")"
log "triangle rows: $TRI_ROWS (expected $((n + 1)): a count line plus one per genome)"
[[ "$TRI_ROWS" -eq $((n + 1)) ]] \
  || die "expected $((n + 1)) triangle rows, got $TRI_ROWS"
DECLARED="$(head -1 "$OUT_DIR/mash_triangle.txt" | tr -d '[:space:]')"
[[ "$DECLARED" -eq "$n" ]] \
  || die "triangle header declares $DECLARED genomes, expected $n"

# ---------------------------------------------------------------------------
# MLST
# ---------------------------------------------------------------------------
# --scheme is passed when the caller names one. Forcing the scheme matters:
# left to autodetect, mlst picks per genome by best match, so a handful of
# genomes can silently be typed under a different scheme and their ST numbers
# then mean something else entirely.
# Two scale problems with passing every path on one command line, as the pilot
# did. At 8,172 genomes `$(cat ...)` is about 570 KB of argv, close enough to
# ARG_MAX to be unwise; and mlst walks its inputs one at a time, so a single
# invocation is effectively serial -- hours for the full cohort.
#
# So the list is split into chunks and the chunks run concurrently, each
# writing its own output file. Concurrent appends to one file could interleave
# partial lines, which would corrupt a genome's ST silently; separate files
# concatenated afterwards cannot. mlst emits no header, so concatenation is
# safe, and the chunk files are sorted so the output order is deterministic.
log "typing with mlst${SCHEME:+ (scheme $SCHEME)}, ${MLST_JOBS} concurrent job(s)"
CHUNK_DIR="$OUT_DIR/mlst_chunks"
rm -rf "$CHUNK_DIR"
mkdir -p "$CHUNK_DIR"
split -l "$MLST_CHUNK" -d -a 5 "$INPUT_FILES" "$CHUNK_DIR/chunk."

RUNNER="$CHUNK_DIR/run_chunk.sh"
cat > "$RUNNER" <<RUNNER_EOF
#!/usr/bin/env bash
set -euo pipefail
# mlst is a Perl script with "#!/usr/bin/env perl", so it resolves its
# interpreter against the CALLER's PATH. Without the environment's bin on PATH
# a system Perl is found whose @INC lacks the installed modules, and mlst dies
# on List::MoreUtils -- while "mlst --version" still works. Hence both exports.
export CONDA_PREFIX="$ENV_PREFIX"
export PATH="$ENV_PREFIX/bin:\$PATH"
chunk="\$1"
"$MLST" --quiet --threads 1 ${SCHEME:+--scheme "$SCHEME"} \$(cat "\$chunk") \
  > "\$chunk.out" 2> "\$chunk.err"
RUNNER_EOF
chmod +x "$RUNNER"

CHUNKS=("$CHUNK_DIR"/chunk.?????)
log "mlst chunks: ${#CHUNKS[@]} of up to $MLST_CHUNK genome(s) each"
printf '%s\n' "${CHUNKS[@]}" \
  | xargs -P "$MLST_JOBS" -I{} "$RUNNER" {} \
  || { cat "$CHUNK_DIR"/*.err > "$OUT_DIR/mlst.log" 2>/dev/null || true
       die "mlst failed; see $OUT_DIR/mlst.log"; }

cat "$CHUNK_DIR"/chunk.?????.out > "$OUT_DIR/mlst.tsv"
cat "$CHUNK_DIR"/chunk.?????.err > "$OUT_DIR/mlst.log" 2>/dev/null || true

MLST_ROWS="$(wc -l < "$OUT_DIR/mlst.tsv")"
log "mlst rows: $MLST_ROWS"
[[ "$MLST_ROWS" -eq "$n" ]] || die "expected $n mlst rows, got $MLST_ROWS"
rm -rf "$CHUNK_DIR"

# ---------------------------------------------------------------------------
# Record what ran
# ---------------------------------------------------------------------------
{
  printf 'parameter\tvalue\n'
  printf 'mash_version\t%s\n' "$("$MASH" --version 2>&1 | head -1 | tr -d '\r')"
  printf 'mlst_version\t%s\n' "$("$MLST" --version 2>&1 | head -1 | tr -d '\r')"
  printf 'sketch_size\t%s\n' "$SKETCH_SIZE"
  printf 'kmer\t%s\n' "$KMER"
  printf 'scheme\t%s\n' "${SCHEME:-autodetect}"
  printf 'genomes\t%s\n' "$n"
  printf 'triangle_rows\t%s\n' "$TRI_ROWS"
  printf 'distance_encoding\tmash_triangle_lower\n'
  printf 'mlst_jobs\t%s\n' "$MLST_JOBS"
  printf 'mlst_chunk\t%s\n' "$MLST_CHUNK"
  printf 'reads_mode\tfalse\n'
  printf 'generated_utc\t%s\n' "$(date -u +%Y-%m-%dT%H:%M:%SZ)"
} > "$OUT_DIR/run_parameters.tsv"

rm -f "$INPUT_FILES"
log "done -> $OUT_DIR"
