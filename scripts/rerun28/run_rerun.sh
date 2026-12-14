#!/usr/bin/env bash
# Run a job list from prepare_rerun.sh with GNU parallel, one job per core, each job pinned to its own core.
# See scripts/rerun28/README.md ("Cores") for which cores to use.
#
# Usage:
#   run_rerun.sh [-c cores] [-j jobs] [-s cpu] [-r] [-n] job_list
#
#   -c  comma-separated list of logical CPUs to use, one job per CPU at a time
#       (default: 0,2,4,6,8,10,12,14, which on an i9-13900K under Linux is one hardware thread on each
#       of the 8 P-cores; check with `lscpu -e=CPU,CORE,MAXMHZ`). Use -c none for no pinning.
#   -j  number of jobs at a time (default: the number of CPUs in -c; with -c none, required).
#       With -c, it may be smaller than the number of CPUs; it may not be larger.
#   -s  the CPU that samples each job's clock (clock_log.sh, issue #153); it may not be in -c or a hyperthread
#       sibling of a CPU in -c. Default: the highest-numbered such CPU (on an i9-13900K with the default -c,
#       CPU 31, an E-core). Use -s none for no clock log. Nothing is logged with -c none.
#   -r  resume: skip jobs that the job log marks as finished successfully, and rerun the rest
#       (GNU parallel --resume-failed); a rerun job moves its earlier results file aside first
#   -n  dry run: print what would run, with the CPU each job would get, and exit
#
# The job log (for -r) is <job_list>.joblog. Jobs start longest-first, in the order of the job list.
# A job in slot k always runs on the k-th CPU of -c, so two jobs never share a CPU.

usage() {
  sed -n '2,21p' "$0" | sed 's/^# \{0,1\}//'
}

CORES="0,2,4,6,8,10,12,14"
JOBS=""
CLOCK_CPU=""
RESUME=""
DRY=0
while getopts "c:j:s:rnh" opt; do
  case $opt in
    c) CORES=$OPTARG ;;
    j) JOBS=$OPTARG ;;
    s) CLOCK_CPU=$OPTARG ;;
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

# The clock sampler's CPU (see clock_log.sh): not a job's CPU, nor a hyperthread sibling of one
expand_list() {
  local IFS=, r
  for r in $1; do
    if [[ $r == *-* ]]; then seq "${r%-*}" "${r#*-}"; else echo "$r"; fi
  done
}
CLOCK_INTERVAL=${CLOCK_INTERVAL:-1}
if ! [[ $CLOCK_INTERVAL =~ ^[0-9]*\.?[0-9]+$ ]]; then
  echo "*** ERROR: CLOCK_INTERVAL=${CLOCK_INTERVAL} is not a number of seconds (0 turns the clock log off)."
  exit 1
fi
if awk -v x="$CLOCK_INTERVAL" 'BEGIN { exit !(x + 0 == 0) }'; then
  CLOCK_INTERVAL=0
fi
if [ -z "$PIN" ] || [ "$CLOCK_CPU" == "none" ] || [ "$CLOCK_INTERVAL" == "0" ]; then
  CLOCK_CPU=""
  CLOCK_INTERVAL=0
else
  BUSY=""
  for c in "${CORE_ARR[@]}"; do
    BUSY="$BUSY $(expand_list "$(cat /sys/devices/system/cpu/cpu${c}/topology/thread_siblings_list 2>/dev/null || echo ${c})")"
  done
  BUSY=$(echo $BUSY | tr ' ' '\n' | sort -un)
  # CPUs the sampler may use: online, and allowed for this script (a cpuset or cgroup can narrow them)
  ALLOWED=$(expand_list "$(grep Cpus_allowed_list /proc/$$/status | awk '{print $2}')" | sort -u) # text order, as comm needs
  ONLINE=$(expand_list "$(cat /sys/devices/system/cpu/online)" | sort -u)
  USABLE=$(comm -12 <(echo "$ALLOWED") <(echo "$ONLINE") | sort -rn)
  if [ -n "$CLOCK_CPU" ]; then
    if ! [[ $CLOCK_CPU =~ ^[0-9]+$ ]] || ! echo "$USABLE" | grep -qx "$CLOCK_CPU"; then
      echo "*** ERROR: -s ${CLOCK_CPU} is not an online CPU that this run may use ($(echo $USABLE | tr ' ' '\n' | sort -n | tr '\n' ',' | sed 's/,$//'))."
      exit 1
    fi
    if echo "$BUSY" | grep -qx "$CLOCK_CPU"; then
      echo "*** ERROR: -s ${CLOCK_CPU} is one of the jobs' CPUs or a hyperthread sibling of one ($(echo $BUSY | tr ' ' ','))."
      exit 1
    fi
  else
    for c in $USABLE; do
      if ! echo "$BUSY" | grep -qx "$c"; then
        CLOCK_CPU=$c
        break
      fi
    done
    if [ -z "$CLOCK_CPU" ]; then
      echo "*** WARNING: every CPU is a job's CPU or a sibling of one; no clock log (use fewer CPUs in -c to get one)."
      CLOCK_INTERVAL=0
    fi
  fi
fi

NUM_JOBS=`wc -l < ${JOB_LIST}`
echo "Running ${NUM_JOBS} jobs from ${JOB_LIST}, ${JOBS} at a time, CPUs: ${CORES}."
echo "Job log: ${JOB_LIST}.joblog"
if [ "$CLOCK_INTERVAL" != "0" ]; then
  echo "Clock log: each job's CPU every ${CLOCK_INTERVAL} s, sampled from CPU ${CLOCK_CPU} (cpufreq.csv in each job folder)."
else
  echo "Clock log: off."
fi

# Each job runs as: taskset -c <CPU of its slot> bash -c '<command>' (see pin_run.sh).
# Children (vpc, Gurobi) inherit the affinity. Gurobi runs single-threaded in these settings.
HERE=$(cd "$(dirname "$0")" && pwd)
export PIN CLOCK_CPU CLOCK_INTERVAL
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
