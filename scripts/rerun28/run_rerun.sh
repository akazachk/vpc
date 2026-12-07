#!/usr/bin/env bash
# Run a job list from prepare_rerun.sh with GNU parallel, one job per core, each job pinned to its own core.
# See scripts/rerun28/README.md ("Cores") for which cores to use.
#
# Usage:
#   run_rerun.sh [-c cores] [-j jobs] [-r] [-n] job_list
#
#   -c  comma-separated list of logical CPUs to use, one job per CPU at a time
#       (default: 0,2,4,6,8,10,12,14, which on an i9-13900K under Linux is one hardware thread on each
#       of the 8 P-cores; check with `lscpu -e=CPU,CORE,MAXMHZ`). Use -c none for no pinning.
#   -j  number of jobs at a time (default: the number of CPUs in -c; with -c none, required).
#       With -c, it may be smaller than the number of CPUs; it may not be larger.
#   -r  resume: skip jobs that the job log marks as finished successfully, and rerun the rest
#       (GNU parallel --resume-failed); a rerun job moves its earlier results file aside first
#   -n  dry run: print what would run, with the CPU each job would get, and exit
#
# The job log (for -r) is <job_list>.joblog. Jobs start longest-first, in the order of the job list.
# A job in slot k always runs on the k-th CPU of -c, so two jobs never share a CPU.

usage() {
  sed -n '2,18p' "$0" | sed 's/^# \{0,1\}//'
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
  echo "*** ERROR: give the job list written by prepare_rerun.sh."
  usage
  exit 1
fi
if ! command -v parallel > /dev/null; then
  echo "*** ERROR: GNU parallel not found (on Ubuntu: sudo apt install parallel)."
  exit 1
fi

if [ "$CORES" == "none" ]; then
  if [ -z "$JOBS" ]; then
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
  NUM_CORES=${#CORE_ARR[@]}
  if [ -z "$JOBS" ]; then
    JOBS=$NUM_CORES
  fi
  if [ "$JOBS" -gt "$NUM_CORES" ]; then
    echo "*** ERROR: -j ${JOBS} is larger than the ${NUM_CORES} CPUs in -c ${CORES}."
    exit 1
  fi
  for c in "${CORE_ARR[@]}"; do
    if [ ! -d /sys/devices/system/cpu/cpu${c} ]; then
      echo "*** ERROR: CPU ${c} does not exist on this machine."
      exit 1
    fi
  done
  PIN="$CORES"
fi

NUM_JOBS=`wc -l < ${JOB_LIST}`
echo "Running ${NUM_JOBS} jobs from ${JOB_LIST}, ${JOBS} at a time, CPUs: ${CORES}."
echo "Job log: ${JOB_LIST}.joblog"

# Each job runs as: taskset -c <CPU of its slot> bash -c '<command>' (see pin_run.sh).
# Children (vpc, Gurobi) inherit the affinity. Gurobi runs single-threaded in these settings.
HERE=$(cd "$(dirname "$0")" && pwd)
export PIN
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
