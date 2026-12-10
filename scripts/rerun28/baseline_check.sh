#!/usr/bin/env bash
# No-cut baseline check under the Gurobi version you built with, before the full rerun.
# Runs only the no-cut arm (no cut generation) of all 28 pairs on the rerun's first 2 seeds
# (7919 and 15838) at the pre-registered time limits, then compares with the screen's no-cut times
# (Gurobi 10.0.3). Single-threaded Gurobi with the same seed and settings repeats the same run, so these
# are previews of seeds 1 and 2 of the rerun's no-cut arm.
# About 7.5 core-hours from the screen's times; wall time is set by neos-911970 (up to 2 x 7200 s).
#
# Usage:
#   baseline_check.sh [-o results_dir] [-i instance_dir] [-s solution_dir] [-c cores] [-j jobs]
#   (-o default: ${VPC_DIR}/results/baseline28; -c default 0,2,4,6,8,10; the rest as in prepare_rerun.sh)

usage() {
  sed -n '2,12p' "$0" | sed 's/^# \{0,1\}//'
}
if [ -z "$VPC_DIR" ]; then
  echo "Please define VPC_DIR (the root vpc dir). Exiting."
  exit 1
fi
HERE=$(cd "$(dirname "$0")" && pwd)
OUT=${VPC_DIR}/results/baseline28
INST_ARG=""; SOL_ARG=""; CORES="0,2,4,6,8,10"; JOBS_ARG=""
while getopts "o:i:s:c:j:h" opt; do
  case $opt in
    o) OUT=$OPTARG ;;
    i) INST_ARG="-i $OPTARG" ;;
    s) SOL_ARG="-s $OPTARG" ;;
    c) CORES=$OPTARG ;;
    j) JOBS_ARG="-j $OPTARG" ;;
    h) usage; exit 0 ;;
    *) usage; exit 1 ;;
  esac
done
mkdir -p ${OUT}
OUT=$(cd ${OUT} && pwd)

export RERUN_MODE=baseline28
export RERUN_NUM_RUNS=2
export RERUN_BASELINE=1
JOB_LIST=${OUT}/job_list_baseline28.txt
${HERE}/prepare_rerun.sh -o ${OUT} -l ${JOB_LIST} ${INST_ARG} ${SOL_ARG}
if [ $? -ne 0 ]; then
  echo "*** ERROR: prepare_rerun.sh reported errors (above), e.g. a missing instance file."
  echo "=== Baseline check FAILED."
  exit 1
fi
RES_DIR=${OUT}/`date +%F`/baseline28
${HERE}/run_rerun.sh -c ${CORES} ${JOBS_ARG} ${JOB_LIST}
RUN_STATUS=$?
python3 ${HERE}/compare_baseline.py ${RES_DIR} --out ${OUT}/baseline28_compare.csv
CMP_STATUS=$?
# Fail loudly if any job failed or any pair has no baseline times (issue #145)
if [ $RUN_STATUS -ne 0 ]; then
  echo "*** ERROR: run_rerun.sh reported failed jobs (exit status ${RUN_STATUS}); see ${JOB_LIST}.joblog and the log.out files."
fi
if [ $CMP_STATUS -ne 0 ]; then
  echo "*** ERROR: compare_baseline.py failed (exit status ${CMP_STATUS}); see above."
fi
if [ $RUN_STATUS -ne 0 ] || [ $CMP_STATUS -ne 0 ]; then
  echo "=== Baseline check FAILED."
  exit 1
fi
echo "=== Baseline check finished: every pair has its no-cut times. Look at the flagged pairs above before the full run."
