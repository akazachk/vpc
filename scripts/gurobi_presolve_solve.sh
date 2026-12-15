#!/usr/bin/env bash
# Gurobi presolve-and-solve sweep over an instance tree, one job per physical P-core (issue #177).
#
# For each instance <inst_dir>/<set>/<name>.mps(.gz):
#   1. presolve once with Gurobi -> <pres_dir>/<set>/<name>_presolved.mps.gz   (row in presolve.csv)
#   2. solve the original and the presolved model with num_seeds seeds each (MIPGap=0, IntegralityFocus=1,
#      Threads=1, TimeLimit), one row per seed in <out_dir>/gurobi.csv, each job pinned to one CPU with
#      taskset and its CPU clock logged every second by clock_log.sh
#   3. finalize: merge the rows, add clock summaries, copy each model's best solution over its seeds to
#      <sol_dir>/<set>/<name>_gurobi.mst.gz and <name>_presolved_gurobi.mst.gz (old files go to
#      <sol_dir>/backup_<date>/<set>/; an old solution of an original model stays when no seed proved
#      optimality and the old one is at least as good)
# While the solves run, a sampler (on the clock CPU) also logs the clock of every job CPU, whether busy or
# not, with the core and package temperatures and thermal throttle counters, to
# <out_dir>/clock/machine_<host>_<time>.csv (machine_clock_log.sh); finalize adds per-solve maxima and counter deltas. A snapshot of all CPUs (max/current MHz, governor) and lscpu go
# to <out_dir>/machine_<host>_<time>.csv / .lscpu.txt at the start.
#
# Seeds: seed index k = 1..num_seeds gets Gurobi Seed = base_seed * k, as vpc does for its B&B runs.
# Resuming: run the same command again; finished jobs are skipped, jobs that ended in an error run again.
# With a larger -t, the solves that hit the old time limit run again too (old files go to <out_dir>/superseded/).
# Keep the hyperthread siblings of the job CPUs (1,3,...,13 on rupert5 with the default -c) idle during the run: a busy
# sibling slows the job on that core. The clock samplers run on an E-core (-k), never on a job core.
#
# Usage: gurobi_presolve_solve.sh [options]
#   -i DIR   original instances, in <set>/ subfolders (default ~/instances/original)
#   -p DIR   presolved instances to write (default ~/instances/presolved_gurobi)
#   -s DIR   solutions (default ~/solutions)
#   -o DIR   results folder (default $VPC_DIR/results/<today, YYYY-MM-DD>; VPC_DIR defaults to this repo;
#            to resume a run on a later day, pass its folder with -o)
#   -S LIST  sets, comma-separated (default coral,miplib2,miplib3,miplib2003,miplib2010,miplib2017,neos)
#   -L FILE  only the instances listed in FILE, one <set>/<name> per line
#            (vpc lists such as data/experiments/original.test also work)
#   -n N     seeds per model (default 7)
#   -b N     base seed (default 628, vpc's RANDOM_SEED default; seeds 628, 1256, ..., 4396)
#   -t SEC   time limit per presolve and per solve (default 3600)
#   -c LIST  CPUs to run jobs on, one job per CPU (default 0,2,4,6,8,10,12: one logical CPU per
#            physical P-core of rupert5, an i9-13900K, leaving out core 7 (CPUs 14-15), which runs slower;
#            check with lscpu -e=CPU,CORE,MAXMHZ elsewhere)
#   -k CPU   CPU for the clock samplers (default: highest online CPU that is not a job CPU or its sibling)
#   -I SEC   clock sampling interval (default 1; 0 turns clock logging off)
#   -m MHZ   clock_frac_slow in gurobi.csv = fraction of a solve's time below MHZ (default 5000)
#   -x PHASE all, presolve, solve or finalize (default all)
#   -P PY    python with gurobipy (default python3)
#   -f       redo every job, even finished ones
#   -d       dry run: check python/gurobipy/license/parallel, count the jobs, print the first commands, run nothing
#
# Example (rupert5, in tmux or under nohup):
#   ${VPC_DIR}/scripts/gurobi_presolve_solve.sh -d
#   OUT=${VPC_DIR}/results/$(date +%Y-%m-%d); mkdir -p ${OUT}
#   nohup ${VPC_DIR}/scripts/gurobi_presolve_solve.sh -o ${OUT} > ${OUT}/run.out 2>&1 &

set -u -o pipefail
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
VPC_DIR="${VPC_DIR:-$(cd "${SCRIPT_DIR}/.." && pwd)}"

INST_DIR="${HOME}/instances/original"
PRES_DIR="${HOME}/instances/presolved_gurobi"
SOL_DIR="${HOME}/solutions"
OUT_DIR="${VPC_DIR}/results/$(date +%Y-%m-%d)"
SETS="coral,miplib2,miplib3,miplib2003,miplib2010,miplib2017,neos"
LIST=""
NUM_SEEDS=7
BASE_SEED=628
TIMELIMIT=3600
CPUS="0,2,4,6,8,10,12"
CLOCK_CPU_ARG=""
INTERVAL=1
SLOW_MHZ=5000
PHASE=all
PY=python3
FORCE=""
DRY=0

while getopts "i:p:s:o:S:L:n:b:t:c:k:I:m:x:P:fdh" opt; do
  case $opt in
    i) INST_DIR=$OPTARG ;;
    p) PRES_DIR=$OPTARG ;;
    s) SOL_DIR=$OPTARG ;;
    o) OUT_DIR=$OPTARG ;;
    S) SETS=$OPTARG ;;
    L) LIST=$OPTARG ;;
    n) NUM_SEEDS=$OPTARG ;;
    b) BASE_SEED=$OPTARG ;;
    t) TIMELIMIT=$OPTARG ;;
    c) CPUS=$OPTARG ;;
    k) CLOCK_CPU_ARG=$OPTARG ;;
    I) INTERVAL=$OPTARG ;;
    m) SLOW_MHZ=$OPTARG ;;
    x) PHASE=$OPTARG ;;
    P) PY=$OPTARG ;;
    f) FORCE="--force" ;;
    d) DRY=1 ;;
    h) sed -n '2,/^set -u/p' "$0" | sed '$d' | sed 's/^# \{0,1\}//'; exit 0 ;;
    *) echo "Unknown option; see -h" >&2; exit 2 ;;
  esac
done
case $PHASE in all|presolve|solve|finalize) ;; *) echo "-x must be all, presolve, solve or finalize" >&2; exit 2 ;; esac

# Absolute paths, so that the job commands work from any folder
OUT_DIR=$(realpath -m "$OUT_DIR"); PRES_DIR=$(realpath -m "$PRES_DIR"); SOL_DIR=$(realpath -m "$SOL_DIR")
INST_DIR=$(cd "$INST_DIR" 2> /dev/null && pwd) || { echo "No instance folder ${INST_DIR}" >&2; exit 1; }
[ $DRY -eq 0 ] && mkdir -p "$OUT_DIR" "$PRES_DIR" "$SOL_DIR"
[ -n "$LIST" ] && LIST=$(cd "$(dirname "$LIST")" && pwd)/$(basename "$LIST")
PYSCRIPT="${SCRIPT_DIR}/gurobi_presolve_solve.py"
export VPC_COMMIT=$(git -C "$SCRIPT_DIR" rev-parse --short HEAD 2> /dev/null)$([ -z "$(git -C "$SCRIPT_DIR" status --porcelain -- . 2> /dev/null)" ] || echo "-dirty")

# ---- checks
command -v parallel > /dev/null || { echo "GNU parallel not found" >&2; exit 1; }
command -v taskset > /dev/null || { echo "taskset not found" >&2; exit 1; }
command -v flock > /dev/null || { echo "flock not found" >&2; exit 1; }
GRB_INFO=$("$PY" -c 'import gurobipy as gp, sys
env = gp.Env(params={"OutputFlag": 0})
print("gurobipy", gp.__version__, "Gurobi", ".".join(map(str, gp.gurobi.version())), "python", sys.version.split()[0])' 2>&1) \
  || { echo "${PY} cannot start gurobipy with a license:" >&2; echo "$GRB_INFO" >&2; exit 1; }
echo "## ${GRB_INFO}; vpc ${VPC_COMMIT}; host $(hostname)"

IFS=, read -r -a CPU_ARR <<< "$CPUS"
NJOBS=${#CPU_ARR[@]}
expand_list() { local IFS=, r; for r in $1; do if [[ $r == *-* ]]; then seq "${r%-*}" "${r#*-}"; else echo "$r"; fi; done; }
BUSY=""
for c in "${CPU_ARR[@]}"; do
  [ -d /sys/devices/system/cpu/cpu$c ] || { echo "CPU ${c} (from -c) does not exist on $(hostname)" >&2; exit 1; }
  BUSY="$BUSY $(expand_list "$(cat /sys/devices/system/cpu/cpu$c/topology/thread_siblings_list 2> /dev/null || echo $c)")"
done
if [ -n "$CLOCK_CPU_ARG" ]; then
  CLOCK_CPU=$CLOCK_CPU_ARG
else
  CLOCK_CPU=""
  for c in $(expand_list "$(cat /sys/devices/system/cpu/online)" | sort -rn); do
    if ! echo $BUSY | tr ' ' '\n' | grep -qx "$c"; then CLOCK_CPU=$c; break; fi
  done
fi
echo "## jobs on CPUs ${CPUS} (${NJOBS} at a time); clock samplers on CPU ${CLOCK_CPU:-none}, every ${INTERVAL} s"
echo "## instances ${INST_DIR} (sets ${SETS})${LIST:+, list ${LIST}}; presolved ${PRES_DIR}; solutions ${SOL_DIR}; results ${OUT_DIR}"
echo "## ${NUM_SEEDS} seeds (${BASE_SEED} x 1..${NUM_SEEDS}), time limit ${TIMELIMIT} s, MIPGap=0 IntegralityFocus=1 Threads=1"

JOBARGS=(--inst_dir "$INST_DIR" --presolved_dir "$PRES_DIR" --out_dir "$OUT_DIR" --sets "$SETS"
         --num_seeds "$NUM_SEEDS" --base_seed "$BASE_SEED" --timelimit "$TIMELIMIT" $FORCE)
[ -n "$LIST" ] && JOBARGS+=(--list "$LIST")

if [ $DRY -eq 1 ]; then
  for ph in presolve solve; do
    echo "## ${ph} jobs (solve counts assume the presolve rows already written):"
    "$PY" "$PYSCRIPT" jobs --phase $ph "${JOBARGS[@]}" --dry_run | sed -n '1,3p' \
      || { echo "Listing the ${ph} jobs failed" >&2; exit 1; }
  done
  echo "## dry run: nothing was run"
  exit 0
fi

# One driver per results folder: a second one would move the files of running jobs to superseded/
exec 9> "${OUT_DIR}/.lock"
# (parallel and its jobs keep the lock if the driver is killed while they run). To refresh the solutions
# during a run, call gurobi_presolve_solve.py finalize directly, with the same --out_dir and --sol_dir.
flock -n 9 || { echo "Another gurobi_presolve_solve.sh, or jobs it started, still use ${OUT_DIR} (see: fuser -v ${OUT_DIR}/.lock)" >&2; exit 1; }

mkdir -p "$OUT_DIR/clock"
STAMP=$(date +%Y%m%d-%H%M%S)
HOST=$(hostname -s)
{
  echo "cpu,core_id,max_mhz,cur_mhz,governor"
  for d in /sys/devices/system/cpu/cpu[0-9]*; do
    c=${d##*cpu}
    echo "${c},$(cat $d/topology/core_id 2> /dev/null),$(( $(cat $d/cpufreq/cpuinfo_max_freq 2> /dev/null || echo 0) / 1000 )),$(( $(cat $d/cpufreq/scaling_cur_freq 2> /dev/null || echo 0) / 1000 )),$(cat $d/cpufreq/scaling_governor 2> /dev/null)"
  done | sort -n
} > "${OUT_DIR}/machine_${HOST}_${STAMP}.csv"
lscpu > "${OUT_DIR}/machine_${HOST}_${STAMP}.lscpu.txt" 2>&1

# Runs the job commands on stdin with GNU parallel, each pinned to one CPU of $CPUS (pin_run.sh)
run_jobs() {
  local name=$1
  PIN="$CPUS" CLOCK_CPU="$CLOCK_CPU" CLOCK_INTERVAL="$INTERVAL" parallel --will-cite -j "$NJOBS" --line-buffer \
    --joblog "${OUT_DIR}/joblog_${name}_${STAMP}.txt" "$(printf '%q' "${SCRIPT_DIR}/pin_run.sh")" {%} {}
}

# Lists the jobs of phase $1 and runs them; stops the driver if the listing fails. parallel's exit status is
# the number of failed jobs (their rows say why); those are reported, and the run goes on.
run_phase() {
  local ph=$1 joblist st
  joblist=$("$PY" "$PYSCRIPT" jobs --phase "$ph" "${JOBARGS[@]}") || { echo "Listing the ${ph} jobs failed; stopping" >&2; exit 1; }
  [ -z "$joblist" ] && return 0
  printf '%s\n' "$joblist" | run_jobs "$ph"
  st=$?
  if [ $st -gt 101 ]; then  # 255: parallel's own error; 128+n: killed by signal n
    echo "## parallel failed (status ${st}) in the ${ph} phase; stopping" >&2; exit 1
  elif [ $st -gt 0 ]; then
    echo "## $([ $st -eq 101 ] && echo 'more than 100' || echo $st) ${ph} jobs ended with an error (see their rows and ${OUT_DIR}/joblog_${ph}_${STAMP}.txt)" >&2
  fi
  return 0
}

# Sampler of every job CPU (clock, temperatures, throttle counters) for the whole solve phase
MACHINE_PID=""
start_machine_sampler() {
  [ -z "$CLOCK_CPU" ] && return
  awk -v x="$INTERVAL" 'BEGIN { exit !(x + 0 > 0) }' || return
  # 9>&-: the sampler must not hold the results-folder lock (it would outlive a killed driver)
  taskset -c "$CLOCK_CPU" "${SCRIPT_DIR}/machine_clock_log.sh" "${OUT_DIR}/clock/machine_${HOST}_${STAMP}.csv" "$CPUS" "$INTERVAL" 9>&- &
  MACHINE_PID=$!
}
stop_machine_sampler() { [ -n "$MACHINE_PID" ] && kill "$MACHINE_PID" 2> /dev/null; MACHINE_PID=""; }
trap 'stop_machine_sampler' EXIT
trap 'stop_machine_sampler; exit 130' INT TERM

if [ "$PHASE" = all ] || [ "$PHASE" = presolve ]; then
  echo "## $(date '+%F %T') presolve"
  run_phase presolve
fi
if [ "$PHASE" = all ] || [ "$PHASE" = solve ]; then
  echo "## $(date '+%F %T') solve"
  start_machine_sampler
  run_phase solve
  stop_machine_sampler
fi
if [ "$PHASE" = all ] || [ "$PHASE" = finalize ]; then
  echo "## $(date '+%F %T') finalize"
  "$PY" "$PYSCRIPT" finalize --out_dir "$OUT_DIR" --sol_dir "$SOL_DIR" --slow_mhz "$SLOW_MHZ" \
    || { echo "finalize failed" >&2; exit 1; }
fi
echo "## $(date '+%F %T') done; log ${OUT_DIR}/gurobi.csv"
