#!/usr/bin/env bash
# Identity smoke check: does a vpc binary still give the same cuts and branch-and-bound results
# with default settings on a small, fixed set of (instance, depth) pairs?
#
# Usage:
#   test/identity_smoke.sh [options] run        run every pair once (no comparison)
#   test/identity_smoke.sh [options] baseline   run every pair N times, classify each pair as stable or unstable,
#                                               and save the classification to the baseline directory
#   test/identity_smoke.sh [options] compare    run every pair (once by default) and compare with the saved baseline
#
# Options:
#   -b, --vpc PATH        vpc binary to run (default: Release/vpc)
#   -n, --repeats N       runs per pair (default: 10 for baseline, which needs at least 2; 1 otherwise)
#   -j, --jobs J          runs in parallel (default: 4)
#   -o, --out DIR         where the runs are written (default: results/identity_smoke/<mode>)
#   -B, --baseline DIR    baseline directory (default: test/identity_baseline)
#   -f, --force           baseline: overwrite an existing baseline (reference.json) in the baseline directory
#   --only REGEX          only pairs whose name (e.g., bm23_d8) matches the extended regex
#   --list                print the pairs and exit
#   -h, --help            print this help
#
# Relative paths are relative to the root of the repository; the script runs from there.
#
# Each run writes, under <out>/<instance>_d<depth>/run<k>/: the saved cuts (cuts.txt, from --save_cuts),
# the log (log.csv, from --logfile), stdout/stderr (out.txt), the command (cmd.txt) and the exit code (exit_code).
#
# A pair is stable if all N saved cut files of the baseline are identical; the value of GEN_TIME in the cut
# file (the cut generation time) is the only thing that is ignored. In compare mode, a stable pair must give
# the same cut file and the same values in the log columns that test/identity_compare.py lists (exit reason,
# bounds, branch-and-bound objective, bound and node columns; never time columns). Log columns are read by
# their header name; parameters (except paths) are compared too. A compared column that already varied between
# the baseline runs of a stable pair is not compared for that pair (compare prints "k columns not compared"),
# and a column that is in only one of the two logs is reported, not failed. Unstable pairs are only reported
# (compare counts runs that give a cut file not seen in the baseline). compare exits with status 1 if a stable
# pair differs, a run fails, or a pair is missing from the baseline.

set -u

ROOT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "${ROOT_DIR}" || exit 2

INSTANCE_DIR="data/instances/original/miplib2"
OPTFILE="data/ip_obj.csv"
# Options passed to every run, besides -f, -d, --save_cuts, and --logfile
VPC_OPTIONS=(--optfile="${OPTFILE}" --rounds=1 -t 600 --bb_runs=2 --bb_mode=11 --bb_strategy=530)
# Wall-clock limit for one run, when the timeout command is available
RUN_TIMEOUT=3600

# The pairs: instance and disjunction depth (-d)
PAIRS=()
for inst in bm23 egout misc03 p0201 stein27 mod008 lseu p0282; do
  for d in 8 32; do PAIRS+=("${inst} ${d}"); done
done
for inst in p0033 dcmulti; do
  for d in 2 8 32; do PAIRS+=("${inst} ${d}"); done
done

usage() {
  sed -n '2,/^$/p' "${BASH_SOURCE[0]}" | sed 's/^# \{0,1\}//'
}

VPC="Release/vpc"
REPEATS=""
JOBS=4
OUT=""
BASELINE_DIR="test/identity_baseline"
ONLY=""
FORCE=0
MODE=""
LIST=0
while [ $# -gt 0 ]; do
  case "$1" in
    -b|--vpc) VPC="$2"; shift 2 ;;
    --vpc=*) VPC="${1#*=}"; shift ;;
    -n|--repeats) REPEATS="$2"; shift 2 ;;
    --repeats=*) REPEATS="${1#*=}"; shift ;;
    -j|--jobs) JOBS="$2"; shift 2 ;;
    --jobs=*) JOBS="${1#*=}"; shift ;;
    -o|--out) OUT="$2"; shift 2 ;;
    --out=*) OUT="${1#*=}"; shift ;;
    -B|--baseline) BASELINE_DIR="$2"; shift 2 ;;
    --baseline=*) BASELINE_DIR="${1#*=}"; shift ;;
    --only) ONLY="$2"; shift 2 ;;
    --only=*) ONLY="${1#*=}"; shift ;;
    -f|--force) FORCE=1; shift ;;
    --list) LIST=1; shift ;;
    -h|--help) usage; exit 0 ;;
    run|baseline|compare) MODE="$1"; shift ;;
    *) echo "identity_smoke.sh: unknown argument: $1" >&2; usage >&2; exit 2 ;;
  esac
done

# Select the pairs
SELECTED=()
for p in "${PAIRS[@]}"; do
  set -- $p
  name="${1}_d${2}"
  if [ -z "${ONLY}" ] || [[ "${name}" =~ ${ONLY} ]]; then SELECTED+=("$p"); fi
done
if [ ${#SELECTED[@]} -eq 0 ]; then
  echo "identity_smoke.sh: no pair matches --only ${ONLY}" >&2
  exit 2
fi
if [ ${LIST} -eq 1 ]; then
  for p in "${SELECTED[@]}"; do set -- $p; echo "${1}_d${2}  ${INSTANCE_DIR}/${1}.mps.gz  -d ${2}"; done
  exit 0
fi
if [ -z "${MODE}" ]; then
  echo "identity_smoke.sh: give a mode: run, baseline, or compare" >&2
  usage >&2
  exit 2
fi
if [ -z "${REPEATS}" ]; then
  if [ "${MODE}" = "baseline" ]; then REPEATS=10; else REPEATS=1; fi
fi
is_positive_int() { [[ "$1" =~ ^[0-9]+$ ]] && [ "$1" -ge 1 ]; }
if ! is_positive_int "${REPEATS}"; then
  echo "identity_smoke.sh: -n must be a positive integer (got: ${REPEATS})" >&2
  exit 2
fi
if ! is_positive_int "${JOBS}"; then
  echo "identity_smoke.sh: -j must be a positive integer (got: ${JOBS})" >&2
  exit 2
fi
if [ "${MODE}" = "baseline" ] && [ "${REPEATS}" -lt 2 ]; then
  echo "identity_smoke.sh: baseline needs at least 2 runs per pair (-n)" >&2
  exit 2
fi
if [ "${MODE}" = "baseline" ] && [ -e "${BASELINE_DIR}/reference.json" ] && [ ${FORCE} -eq 0 ]; then
  echo "identity_smoke.sh: ${BASELINE_DIR}/reference.json exists; pass --force to overwrite it, or use -B for another directory" >&2
  exit 2
fi
if [ -z "${OUT}" ]; then OUT="results/identity_smoke/${MODE}"; fi

# Check the inputs: fail loudly if anything is missing
if [ ! -x "${VPC}" ]; then
  echo "identity_smoke.sh: vpc binary not found or not executable: ${VPC}" >&2
  exit 2
fi
if ! command -v python3 > /dev/null 2>&1; then
  echo "identity_smoke.sh: python3 is needed" >&2
  exit 2
fi
if [ ! -f "${OPTFILE}" ]; then
  echo "identity_smoke.sh: missing ${OPTFILE}" >&2
  exit 2
fi
missing=0
for p in "${SELECTED[@]}"; do
  set -- $p
  if [ ! -f "${INSTANCE_DIR}/${1}.mps.gz" ]; then
    echo "identity_smoke.sh: missing instance ${INSTANCE_DIR}/${1}.mps.gz" >&2
    missing=1
  fi
done
if [ ${missing} -ne 0 ]; then exit 2; fi
if [ "${MODE}" = "compare" ] && [ ! -f "${BASELINE_DIR}/reference.json" ]; then
  echo "identity_smoke.sh: no baseline in ${BASELINE_DIR} (run the baseline mode first)" >&2
  exit 2
fi

if [ -e "${OUT}" ] && [ -n "$(ls -A "${OUT}" 2> /dev/null)" ]; then
  echo "identity_smoke.sh: output directory ${OUT} is not empty; remove it or give another one with --out" >&2
  exit 2
fi
mkdir -p "${OUT}" || exit 2

TIMEOUT_CMD=""
if command -v timeout > /dev/null 2>&1; then TIMEOUT_CMD="timeout ${RUN_TIMEOUT}"; fi

# Run one (instance, depth, repetition); called through xargs
run_one() {
  local inst="$1" d="$2" rep="$3"
  local dir="${OUT}/${inst}_d${d}/run${rep}"
  local opts
  read -r -a opts <<< "${VPC_OPTIONS_STR}"
  mkdir -p "${dir}"
  local cmd=("${VPC}" -f "${INSTANCE_DIR}/${inst}.mps.gz" -d "${d}" "${opts[@]}"
      --save_cuts="${dir}/cuts.txt" --logfile="${dir}/log.csv")
  echo "${cmd[*]}" > "${dir}/cmd.txt"
  ${TIMEOUT_CMD} "${cmd[@]}" > "${dir}/out.txt" 2>&1
  local rc=$?
  echo "${rc}" > "${dir}/exit_code"
  echo "  done ${inst}_d${d} run${rep} (exit ${rc})"
}

export OUT VPC INSTANCE_DIR TIMEOUT_CMD
export VPC_OPTIONS_STR="${VPC_OPTIONS[*]}"
export -f run_one

echo "identity_smoke.sh ${MODE}: ${#SELECTED[@]} pairs x ${REPEATS} runs with ${VPC}, ${JOBS} at a time, into ${OUT}"
start=$(date +%s)
for rep in $(seq 1 "${REPEATS}"); do
  for p in "${SELECTED[@]}"; do echo "$p ${rep}"; done
done | xargs -P "${JOBS}" -L 1 bash -c 'run_one "$@"' _
echo "identity_smoke.sh: runs took $(( $(date +%s) - start )) seconds"

PAIR_NAMES=()
for p in "${SELECTED[@]}"; do set -- $p; PAIR_NAMES+=("${1}_d${2}"); done

case "${MODE}" in
  run)
    python3 test/identity_compare.py summarize --runs "${OUT}" --repeats "${REPEATS}" "${PAIR_NAMES[@]}"
    ;;
  baseline)
    python3 test/identity_compare.py baseline --runs "${OUT}" --repeats "${REPEATS}" --baseline "${BASELINE_DIR}" \
        --options "${VPC_OPTIONS[*]}" "${PAIR_NAMES[@]}"
    ;;
  compare)
    python3 test/identity_compare.py compare --runs "${OUT}" --repeats "${REPEATS}" --baseline "${BASELINE_DIR}" \
        "${PAIR_NAMES[@]}"
    ;;
esac
