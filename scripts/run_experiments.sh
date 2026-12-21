#!/usr/bin/env bash
# Run a job list from prepare_run.sh, several jobs at a time, each job pinned to its own CPU.
#
# Usage:
#   run_experiments.sh [-c cpus] [-j jobs] [-r] [-n] job_list
#
#   -c  comma-separated list of logical CPUs to use, one job per CPU at a time
#       (default: 0,2,4,6,8,10,12,14, which on an i9-13900K under Linux is one hardware thread on each
#       of the 8 P-cores; check with `lscpu -e=CPU,CORE,MAXMHZ`). Use -c none for no pinning.
#   -j  number of jobs at a time (default: the number of CPUs in -c; with -c none, required).
#       With -c, it may be smaller than the number of CPUs; it may not be larger.
#   -r  resume: skip jobs that the job log marks as finished successfully, and rerun the rest
#       (GNU parallel --resume-failed); a rerun job moves its earlier results file aside first
#   -n  dry run: print what would run, with the slot of each job, and exit
#
# Jobs run with GNU parallel (on Ubuntu: sudo apt install parallel), in the order of the job list, and a job in
# slot k always runs on the k-th CPU of -c (with taskset, through pin_run.sh), so two jobs never share a CPU.
# The job log (for -r) is <job_list>.joblog. Without GNU parallel, the jobs run one at a time on the first CPU
# of -c (no -r then).
#
# Which CPUs to use: timing comparisons need every job on the same kind of core, alone on it. On a CPU with
# P-cores and E-cores (such as the i9-13900K: 8 P-cores with two hardware threads each, CPUs 0-15, and
# 16 E-cores, CPUs 16-31), use one thread per P-core (-c 0,2,4,6,8,10 keeps two P-cores free for other
# work), not the E-cores, nor both threads of one P-core, and avoid other heavy work on the machine.

usage() {
  sed -n '2,25p' "$0" | sed 's/^# \{0,1\}//'
}

CORES="0,2,4,6,8,10,12,14"
JOBS=""
RESUME=""
DRY=0
while getopts "c:j:rnh" opt; do
  case $opt in
    c) CORES=$OPTARG ;;
    j) JOBS=$OPTARG ;;
    r) RESUME="--resume-failed" ;;
    n) DRY=1 ;;
    h) usage; exit 0 ;;
    *) usage; exit 1 ;;
  esac
done
shift $((OPTIND-1))
JOB_LIST=$1
if [ -z "$JOB_LIST" ] || [ ! -f "$JOB_LIST" ]; then
  echo "*** ERROR: give the job list written by prepare_run.sh."
  usage
  exit 1
fi
if [ -n "$JOBS" ] && ! [[ $JOBS =~ ^[1-9][0-9]*$ ]]; then
  echo "*** ERROR: -j ${JOBS} is not a positive number."
  exit 1
fi

HAVE_PARALLEL=1
if ! command -v parallel > /dev/null; then
  HAVE_PARALLEL=0
fi

if [ "$CORES" == "none" ]; then
  if [ -z "$JOBS" ] && [ $HAVE_PARALLEL -eq 1 ]; then
    echo "*** ERROR: with -c none, give the number of jobs with -j."
    exit 1
  fi
  PIN=""
else
  if ! command -v taskset > /dev/null; then
    echo "*** ERROR: taskset not found (part of util-linux); use -c none to run without pinning."
    exit 1
  fi
  IFS=, read -r -a CORE_ARR <<< "$CORES"
  if [ $HAVE_PARALLEL -eq 0 ]; then
    # One job at a time, on the first CPU of -c; the other CPUs and -j are not used
    CORE_ARR=( "${CORE_ARR[0]}" )
    JOBS=1
  fi
  NUM_CORES=${#CORE_ARR[@]}
  if [ -z "$JOBS" ]; then
    JOBS=$NUM_CORES
  fi
  if [ "$JOBS" -gt "$NUM_CORES" ]; then
    echo "*** ERROR: -j ${JOBS} is larger than the ${NUM_CORES} CPUs in -c ${CORES}."
    exit 1
  fi
  for c in "${CORE_ARR[@]}"; do
    if ! [[ $c =~ ^[0-9]+$ ]] || [ ! -d /sys/devices/system/cpu/cpu${c} ]; then
      echo "*** ERROR: CPU ${c} does not exist on this machine."
      exit 1
    fi
  done
  PIN="$CORES"
fi

HERE=$(cd "$(dirname "$0")" && pwd)
export PIN
NUM_JOBS=`wc -l < ${JOB_LIST}`

if [ $HAVE_PARALLEL -eq 0 ]; then
  if [ -n "$RESUME" ]; then
    echo "*** ERROR: -r needs GNU parallel (on Ubuntu: sudo apt install parallel)."
    exit 1
  fi
  echo "*** WARNING: GNU parallel not found (on Ubuntu: sudo apt install parallel); running the jobs one at a time."
  if [ -n "$PIN" ]; then
    PIN=${CORE_ARR[0]}
  fi
  echo "Running ${NUM_JOBS} jobs from ${JOB_LIST}, 1 at a time, CPU: ${PIN:-not pinned}."
  FAILED=0
  while IFS= read -r job || [ -n "$job" ]; do
    if [ -z "$job" ]; then continue; fi
    if [ $DRY -eq 1 ]; then
      echo "${HERE}/pin_run.sh 1 ${job}"
      continue
    fi
    ${HERE}/pin_run.sh 1 "$job" < /dev/null || FAILED=$((FAILED+1))
  done < ${JOB_LIST}
  if [ $DRY -eq 0 ]; then
    echo "Finished; ${FAILED} failed jobs."
  fi
  exit $(( FAILED > 100 ? 100 : FAILED ))
fi

echo "Running ${NUM_JOBS} jobs from ${JOB_LIST}, ${JOBS} at a time, CPUs: ${CORES}."
echo "Job log: ${JOB_LIST}.joblog"

# Each job runs as: taskset -c <CPU of its slot> bash -c '<command>' (see pin_run.sh).
# Children (vpc, Gurobi) inherit the affinity.
if [ $DRY -eq 1 ]; then
  parallel --dry-run -j ${JOBS} ${HERE}/pin_run.sh {%} {} :::: ${JOB_LIST}
  if [ -n "$PIN" ]; then
    echo "(the first argument is the slot; slot k runs on the k-th CPU of ${CORES})"
  fi
  exit 0
fi
parallel -j ${JOBS} ${RESUME} --joblog ${JOB_LIST}.joblog ${HERE}/pin_run.sh {%} {} :::: ${JOB_LIST}
STATUS=$?
echo "Finished; GNU parallel exit status ${STATUS} (number of failed jobs, or >100 for other errors). See ${JOB_LIST}.joblog."
exit $STATUS
