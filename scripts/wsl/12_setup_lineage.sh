#!/usr/bin/env bash
#
# AMR-TRACE | M5 lineage tooling: pinned install, verified before use
#
# Creates ONE micromamba environment holding mash, PopPUNK and mlst at exactly
# the versions declared in configs/lineage.yaml, then verifies that what is
# installed is what was declared and refuses to write its lock file otherwise.
# Same discipline as scripts/wsl/10_setup_amrfinder.sh: a version recorded in a
# manifest is worthless if nothing checked it.
#
# Reuses the micromamba installed and checksum-verified by M3. If it is
# missing, this script stops rather than downloading one, so there is exactly
# one place in the project that fetches an installer.
#
# Nothing outside --wsl-root is written and no shell profile is modified.
#
# Usage (normally invoked by scripts/12_setup_lineage.py):
#   bash 12_setup_lineage.sh \
#       --wsl-root "$HOME/amrtrace" \
#       --env-name lineage-v1 \
#       --mash-version 2.3 --poppunk-version 2.7.8 --mlst-version 2.35.0 \
#       --lock-out /mnt/c/.../configs/lineage_versions.lock.json

set -euo pipefail

WSL_ROOT=""
ENV_NAME=""
MASH_VERSION=""
POPPUNK_VERSION=""
MLST_VERSION=""
SETUPTOOLS_CONSTRAINT="setuptools<81"
GRAPHTOOL_CONSTRAINT="graph-tool<3"
LOCK_OUT=""
FORCE=0

die() { printf 'ERROR: %s\n' "$*" >&2; exit 1; }
log() { printf '[setup] %s\n' "$*"; }

while [[ $# -gt 0 ]]; do
  case "$1" in
    --wsl-root)        WSL_ROOT="${2:-}";        shift 2 ;;
    --env-name)        ENV_NAME="${2:-}";        shift 2 ;;
    --mash-version)    MASH_VERSION="${2:-}";    shift 2 ;;
    --poppunk-version) POPPUNK_VERSION="${2:-}"; shift 2 ;;
    --mlst-version)    MLST_VERSION="${2:-}";    shift 2 ;;
    --lock-out)        LOCK_OUT="${2:-}";        shift 2 ;;
    --force)           FORCE=1;                  shift ;;
    *) die "unknown argument: $1" ;;
  esac
done

[[ -n "$WSL_ROOT"        ]] || die "--wsl-root is required"
[[ -n "$ENV_NAME"        ]] || die "--env-name is required"
[[ -n "$MASH_VERSION"    ]] || die "--mash-version is required"
[[ -n "$POPPUNK_VERSION" ]] || die "--poppunk-version is required"
[[ -n "$MLST_VERSION"    ]] || die "--mlst-version is required"
[[ -n "$LOCK_OUT"        ]] || die "--lock-out is required"

# Versions reach a shell command line and a directory name, so they are
# validated rather than trusted. Same reasoning as the accession check in
# scripts/07_run_amrfinder.py.
for pair in "mash:$MASH_VERSION" "poppunk:$POPPUNK_VERSION" "mlst:$MLST_VERSION"; do
  value="${pair#*:}"
  [[ "$value" =~ ^[0-9]+(\.[0-9]+)*$ ]] \
    || die "${pair%%:*} version is not a plain dotted version: ${value}"
done
[[ "$ENV_NAME" =~ ^[A-Za-z0-9][A-Za-z0-9._-]{0,63}$ ]] \
  || die "--env-name is not a safe directory name: $ENV_NAME"

# Expand a leading tilde here, as scripts/wsl/10_setup_amrfinder.sh does. The
# driver passes the config value unchanged and the arguments do not go through
# a shell, so "~" and "$HOME" both arrive literally and must be resolved on
# this side.
WSL_ROOT="${WSL_ROOT/#\~/$HOME}"

case "$WSL_ROOT" in
  /mnt/*) die "--wsl-root is on the Windows filesystem ($WSL_ROOT).
       Conda environments on /mnt are slow enough to look broken and symlinks
       behave differently across the 9p boundary. Use a path under \$HOME." ;;
esac

MICROMAMBA="$WSL_ROOT/bin/micromamba"
MAMBA_ROOT="$WSL_ROOT/mamba"
ENV_PREFIX="$WSL_ROOT/envs/$ENV_NAME"

[[ -x "$MICROMAMBA" ]] || die "micromamba is not at $MICROMAMBA.
       M3's scripts/wsl/10_setup_amrfinder.sh installs and checksum-verifies
       it. Run the M3 setup first; this script deliberately does not download
       an installer, so that only one place in the project does."

export MAMBA_ROOT_PREFIX="$MAMBA_ROOT"

log "micromamba  : $MICROMAMBA"
log "environment : $ENV_PREFIX"
log "declared    : mash $MASH_VERSION, poppunk $POPPUNK_VERSION, mlst $MLST_VERSION"

if [[ -d "$ENV_PREFIX" && "$FORCE" -eq 0 ]]; then
  log "environment already exists; verifying it (pass --force to rebuild)"
else
  [[ "$FORCE" -eq 1 && -d "$ENV_PREFIX" ]] && { log "removing $ENV_PREFIX"; rm -rf "$ENV_PREFIX"; }
  log "creating the environment (about 444 MB of download)"
  "$MICROMAMBA" create -y -p "$ENV_PREFIX" \
    -c conda-forge -c bioconda \
    "mash==$MASH_VERSION" \
    "poppunk==$POPPUNK_VERSION" \
    "mlst==$MLST_VERSION" \
    "$SETUPTOOLS_CONSTRAINT" \
    "$GRAPHTOOL_CONSTRAINT" \
    || die "environment creation failed"
fi

export CONDA_PREFIX="$ENV_PREFIX"
PATH="$ENV_PREFIX/bin:$PATH"
export PATH

# ---------------------------------------------------------------------------
# Observe what is actually installed
# ---------------------------------------------------------------------------
for exe in mash poppunk mlst; do
  [[ -x "$ENV_PREFIX/bin/$exe" ]] || die "$exe is not executable in $ENV_PREFIX/bin"
done

# mash prints its version on a line of its own as "Mash version 2.3".
OBSERVED_MASH="$("$ENV_PREFIX/bin/mash" --version 2>&1 | tr -d '\r' | head -1 | grep -oE '[0-9]+(\.[0-9]+)+' | head -1 || true)"
# PopPUNK prints "PopPUNK v2.7.8".
OBSERVED_POPPUNK="$("$ENV_PREFIX/bin/poppunk" --version 2>&1 | tr -d '\r' | grep -oE '[0-9]+(\.[0-9]+)+' | head -1 || true)"
# mlst prints "mlst 2.35.0".
OBSERVED_MLST="$("$ENV_PREFIX/bin/mlst" --version 2>&1 | tr -d '\r' | grep -oE '[0-9]+(\.[0-9]+)+' | head -1 || true)"

log "observed    : mash ${OBSERVED_MASH:-?}, poppunk ${OBSERVED_POPPUNK:-?}, mlst ${OBSERVED_MLST:-?}"

MISMATCH=0
check_version() {
  local name="$1" declared="$2" observed="$3"
  if [[ -z "$observed" ]]; then
    printf 'ERROR: could not determine the installed %s version\n' "$name" >&2
    MISMATCH=1
  elif [[ "$observed" != "$declared" ]]; then
    printf 'ERROR: %s version mismatch -- declared %s, installed %s\n' \
      "$name" "$declared" "$observed" >&2
    MISMATCH=1
  fi
}
check_version mash    "$MASH_VERSION"    "$OBSERVED_MASH"
check_version poppunk "$POPPUNK_VERSION" "$OBSERVED_POPPUNK"
check_version mlst    "$MLST_VERSION"    "$OBSERVED_MLST"
[[ "$MISMATCH" -eq 0 ]] || die "declared versions do not match what is installed.
       The lock file was NOT written, so no downstream script will run against
       an environment whose contents are unknown. Fix configs/lineage.yaml or
       rebuild with --force."

# The MLST scheme database ships inside the conda package, so its contents are
# pinned with the tool. Record which schemes are present: an E. coli run that
# silently used no scheme would produce empty ST calls that look like data.
MLST_DB_DIR="$(find "$ENV_PREFIX" -type d -name pubmlst -print -quit 2>/dev/null || true)"
MLST_SCHEMES=0
MLST_HAS_ECOLI=0
# PubMLST carries TWO E. coli schemes and the names are a trap:
#
#   ecoli            dinB icdA pabB polB putP trpA trpB uidA  -- the PASTEUR scheme
#   ecoli_achtman_4  adk fumC gyrB icd mdh purA recA          -- the ACHTMAN scheme
#
# The obvious-looking "ecoli" is Pasteur. Achtman is the one whose numbering
# the AMR literature uses: ST131, ST10, ST69, ST167, ST1193. Typing this pilot
# under Pasteur produced unrecognisable labels (ST43, ST628, ST2) and typed
# only 66 of 100 genomes; Achtman typed 99 of 100 and returned the expected
# dominant lineages. Since the entire point of the MLST cross-check is
# comparability with published population structure, the Achtman scheme is
# what must be present.
if [[ -n "$MLST_DB_DIR" ]]; then
  MLST_SCHEMES="$(find "$MLST_DB_DIR" -mindepth 1 -maxdepth 1 -type d | wc -l)"
  [[ -d "$MLST_DB_DIR/ecoli_achtman_4" ]] && MLST_HAS_ECOLI=1
fi
log "mlst schemes: $MLST_SCHEMES found, ecoli_achtman_4 present: $MLST_HAS_ECOLI"

# mlst must be able to RUN, not merely report a version. It begins
# "#!/usr/bin/env perl", so it resolves Perl against PATH and dies in a BEGIN
# block if it finds a Perl whose @INC lacks the modules this environment
# installed. "mlst --list" exercises that whole stack and was exactly what
# failed when a caller used the absolute path without putting this
# environment's bin on PATH -- while "mlst --version" had looked fine. A
# version check is not a smoke test; M3's lesson, applied unevenly the first
# time this script was written.
MLST_LISTED="$("$ENV_PREFIX/bin/mlst" --list 2>/dev/null | tr ' ' '\n' | grep -c . || true)"
log "mlst --list : $MLST_LISTED scheme(s) returned"
[[ "${MLST_LISTED:-0}" -ge 100 ]] || die "mlst installed and reports a version but
       cannot run: 'mlst --list' returned ${MLST_LISTED:-0} schemes. Its Perl
       dependencies are not resolving. Callers must put $ENV_PREFIX/bin on
       PATH, not just invoke the absolute path."
"$ENV_PREFIX/bin/mlst" --list 2>/dev/null | tr ' ' '\n' | grep -qx ecoli \
  || die "'mlst --list' does not offer the 'ecoli' scheme"

# PopPUNK needs the same treatment, and the first version of this check was
# not deep enough: "import PopPUNK" succeeded while every real command failed,
# because the package's __init__ does not pull in the module that breaks.
# PopPUNK.models is what --create-db and --fit-model load, and it reaches
# PopPUNK.unwords, which imports pkg_resources -- removed in setuptools 81.
# Importing the end of that chain is the check that would have caught it.
"$ENV_PREFIX/bin/python" -c "import pp_sketchlib" >/dev/null 2>&1 \
  || die "pp_sketchlib does not import; PopPUNK cannot sketch"
"$ENV_PREFIX/bin/python" -c "import graph_tool.all as gt; assert hasattr(gt, 'max_cliques')" >/dev/null 2>&1 \
  || die "graph_tool.all has no max_cliques, which PopPUNK --fit-model calls.
       graph-tool 4.x reorganised its API; this environment needs graph-tool<3.
       Worth catching here: --create-db succeeds first, so the failure would
       otherwise arrive only after the expensive sketching step."
"$ENV_PREFIX/bin/python" -c "import PopPUNK.models" >/dev/null 2>&1 \
  || die "PopPUNK reports a version but PopPUNK.models does not import, so every
       --create-db and --fit-model run would fail. Usually setuptools is too
       new: PopPUNK 2.7.8 needs pkg_resources, dropped in setuptools 81."
OBSERVED_SETUPTOOLS="$("$ENV_PREFIX/bin/python" -c 'import setuptools; print(setuptools.__version__)' 2>/dev/null || echo unknown)"
OBSERVED_GRAPHTOOL="$("$ENV_PREFIX/bin/python" -c 'import graph_tool; print(graph_tool.__version__.split()[0])' 2>/dev/null || echo unknown)"
log "poppunk     : PopPUNK.models imports (setuptools $OBSERVED_SETUPTOOLS, graph-tool $OBSERVED_GRAPHTOOL)"
[[ "$MLST_HAS_ECOLI" -eq 1 ]] || die "the bundled PubMLST data has no
       'ecoli_achtman_4' scheme. The similarly named 'ecoli' scheme is Pasteur,
       whose ST numbers are not the ones the E. coli literature uses, so it is
       not a substitute."

# ---------------------------------------------------------------------------
# Smoke test: sketch two real sequences and check the distance is sane
# ---------------------------------------------------------------------------
# A tool that installs and prints a version can still be broken. The test here
# is one that has a known answer: a sequence against ITSELF must give distance
# 0, and against a shuffled version of itself must give a larger distance.
# M3's lesson was that a smoke test whose expected answer is only assumed is
# worse than none -- the first AMRFinderPlus test reported zero hits because
# its premise was false, not because the tool was broken.
SMOKE_DIR="$(mktemp -d)"
cleanup() { rm -rf "$SMOKE_DIR"; }
trap cleanup EXIT

python3 - "$SMOKE_DIR" <<'PYEOF'
import random
import sys

out = sys.argv[1]
random.seed(42)
seq = "".join(random.choice("ACGT") for _ in range(200000))
with open(out + "/a.fna", "w", newline="\n") as handle:
    handle.write(">a\n")
    for i in range(0, len(seq), 70):
        handle.write(seq[i:i + 70] + "\n")
# The same composition, different order: identical base frequencies, so a
# distance driven by composition alone would call these identical.
shuffled = list(seq)
random.shuffle(shuffled)
with open(out + "/b.fna", "w", newline="\n") as handle:
    handle.write(">b\n")
    joined = "".join(shuffled)
    for i in range(0, len(joined), 70):
        handle.write(joined[i:i + 70] + "\n")
PYEOF

"$ENV_PREFIX/bin/mash" sketch -s 1000 -k 21 -o "$SMOKE_DIR/a" "$SMOKE_DIR/a.fna" >/dev/null 2>&1 \
  || die "mash sketch failed on the smoke-test sequence"

SELF_DIST="$("$ENV_PREFIX/bin/mash" dist "$SMOKE_DIR/a.msh" "$SMOKE_DIR/a.fna" | awk '{print $3}')"
OTHER_DIST="$("$ENV_PREFIX/bin/mash" dist "$SMOKE_DIR/a.fna" "$SMOKE_DIR/b.fna" | awk '{print $3}')"
log "smoke test  : self-distance $SELF_DIST, shuffled-distance $OTHER_DIST"

python3 - "$SELF_DIST" "$OTHER_DIST" <<'PYEOF' || die "mash smoke test failed; see the message above"
import sys

self_d, other_d = float(sys.argv[1]), float(sys.argv[2])
if self_d != 0.0:
    print(f"ERROR: a sequence against itself gave distance {self_d}, not 0",
          file=sys.stderr)
    raise SystemExit(1)
if not other_d > self_d:
    print(
        f"ERROR: a shuffled sequence gave distance {other_d}, not greater than "
        f"the self-distance {self_d}. mash is not discriminating by k-mer "
        "content, which is the only thing this project uses it for.",
        file=sys.stderr,
    )
    raise SystemExit(1)
print(f"[setup] smoke test passed: 0.0 against itself, {other_d} against a shuffle")
PYEOF

# ---------------------------------------------------------------------------
# Lock file
# ---------------------------------------------------------------------------
mkdir -p "$(dirname "$LOCK_OUT")"

LOCK_OUT="$LOCK_OUT" \
ENV_PREFIX="$ENV_PREFIX" \
ENV_NAME="$ENV_NAME" \
OBSERVED_MASH="$OBSERVED_MASH" \
OBSERVED_POPPUNK="$OBSERVED_POPPUNK" \
OBSERVED_MLST="$OBSERVED_MLST" \
DECLARED_MASH="$MASH_VERSION" \
DECLARED_POPPUNK="$POPPUNK_VERSION" \
DECLARED_MLST="$MLST_VERSION" \
MLST_DB_DIR="${MLST_DB_DIR:-}" \
MLST_SCHEMES="$MLST_SCHEMES" \
MLST_LISTED="$MLST_LISTED" \
OBSERVED_SETUPTOOLS="$OBSERVED_SETUPTOOLS" \
OBSERVED_GRAPHTOOL="$OBSERVED_GRAPHTOOL" \
SELF_DIST="$SELF_DIST" \
OTHER_DIST="$OTHER_DIST" \
MICROMAMBA="$MICROMAMBA" \
python3 - <<'PYEOF'
import datetime
import json
import os
import platform
import subprocess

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


def micromamba_version() -> str:
    try:
        out = subprocess.run(
            [env["MICROMAMBA"], "--version"],
            capture_output=True, text=True, timeout=60, check=False,
        )
        return out.stdout.strip().splitlines()[0] if out.stdout.strip() else "unknown"
    except (OSError, subprocess.SubprocessError, IndexError):
        return "unknown"


lock = {
    "_comment": (
        "Written by scripts/wsl/12_setup_lineage.sh only after every declared "
        "version was checked against what is installed and the mash smoke test "
        "passed. Downstream scripts read versions from HERE, not from "
        "configs/lineage.yaml, so that they report what ran rather than what "
        "was intended."
    ),
    "written_utc": datetime.datetime.now(datetime.timezone.utc).isoformat(),
    "environment": {
        "name": env["ENV_NAME"],
        "prefix": env["ENV_PREFIX"],
        "micromamba": micromamba_version(),
    },
    "platform": {
        "system": platform.system(),
        "release": platform.release(),
        "machine": platform.machine(),
        "distribution": distribution(),
    },
    "tools": {
        "mash": {
            "declared": env["DECLARED_MASH"],
            "observed": env["OBSERVED_MASH"],
            "executable": env["ENV_PREFIX"] + "/bin/mash",
        },
        "poppunk": {
            "declared": env["DECLARED_POPPUNK"],
            "observed": env["OBSERVED_POPPUNK"],
            "executable": env["ENV_PREFIX"] + "/bin/poppunk",
        },
        "mlst": {
            "declared": env["DECLARED_MLST"],
            "observed": env["OBSERVED_MLST"],
            "executable": env["ENV_PREFIX"] + "/bin/mlst",
            "scheme_database": env.get("MLST_DB_DIR") or None,
            "schemes_present": int(env["MLST_SCHEMES"]),
            "schemes_listed_by_tool": int(env["MLST_LISTED"]),
            "functional_check": (
                "'mlst --list' ran and returned the schemes counted above, "
                "including ecoli. Checked because mlst resolves Perl through "
                "'#!/usr/bin/env perl': given a PATH without this environment's "
                "bin it finds a Perl whose @INC lacks the installed modules and "
                "dies in a BEGIN block, while 'mlst --version' still looks fine. "
                "Callers must put the environment's bin on PATH."
            ),
            "scheme_note": (
                "The PubMLST data ships inside the conda package, so the scheme "
                "version is pinned with the tool rather than fetched live. ST "
                "labels are therefore reproducible, but they are a snapshot and "
                "will not include schemes added to PubMLST after this release."
            ),
        },
    },
    "constraints": {
        "setuptools": {
            "required": "<81",
            "observed": env.get("OBSERVED_SETUPTOOLS"),
            "reason": (
                "PopPUNK 2.7.8 imports pkg_resources, which setuptools removed "
                "in 81. Without this constraint the solver installs 84 and every "
                "PopPUNK command fails on import, while 'poppunk --version' and "
                "a plain 'import PopPUNK' both still succeed."
            ),
        },
        "graph-tool": {
            "required": "<3",
            "observed": env.get("OBSERVED_GRAPHTOOL"),
            "reason": (
                "PopPUNK 2.7.8 calls graph_tool.all.max_cliques, which "
                "graph-tool 4.x no longer exposes. --create-db succeeds and "
                "--fit-model then fails, so without this pin the failure "
                "arrives only after the expensive sketching step."
            ),
        },
    },
    "declared_versions_verified_against_installed": True,
    "smoke_test": {
        "description": (
            "mash distance of a 200 kb random sequence against itself, and "
            "against a shuffle of itself with identical base composition."
        ),
        "self_distance": float(env["SELF_DIST"]),
        "shuffled_distance": float(env["OTHER_DIST"]),
        "passed": True,
    },
}

with open(env["LOCK_OUT"], "w", encoding="utf-8", newline="\n") as handle:
    json.dump(lock, handle, indent=2, sort_keys=True)
    handle.write("\n")
print("[setup] wrote " + env["LOCK_OUT"])
PYEOF

log "done"
log "  environment : $ENV_PREFIX"
log "  lock file   : $LOCK_OUT"
