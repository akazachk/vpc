#!/usr/bin/env bash
# Prepare the job list for the pre-registered rerun of 28 (instance, disj_terms) pairs.
# See scripts/rerun28/README.md for the plan and for how to run the job list.
#
# Usage:
#   prepare_rerun.sh [-o results_dir] [-i instance_dir] [-s solution_dir] [-l job_list]
#
#   -o  where results go (default: ${VPC_DIR}/results); each job writes to
#       <results_dir>/<date>/rerun28/NN_<instance>_d<d>/vpc-rerun28.csv and log.out there
#   -i  root of the instance tree (default: ${HOME}/instances); the pair's path in pairs.csv,
#       e.g. presolved_gurobi/miplib2017/prod1_presolved, is appended with .mps (or .mps.gz/.mps.bz2)
#   -s  root of the solution tree (default: ${HOME}/solutions), as in scripts/prepare_batch.sh
#   -l  name of the job list to write (default: job_list_rerun28.txt in the current directory)
#
# Writes one command per pair. Each command runs both arms (no cuts and VPCs, --bb_mode=11) on the
# same 20 seeds, with the bb0bb settings from scripts/prepare_batch.sh, except for:
#   --random_seed=7919 --bb_runs=20 (fresh seeds 7919*1, ..., 7919*20; bb0bb used 628*1, ..., 628*7)
#   --bb_timelimit taken from pairs.csv (7200 for neos-911970 and neos-911880, 3600 otherwise)
# The commands do not pin cores; run_rerun.sh does that (see README).
#
# For run_test.sh and baseline_check.sh only, these environment variables change the plan's settings:
#   RERUN_PAIRS (pairs file), RERUN_MODE (results subdirectory), RERUN_NUM_RUNS, RERUN_CUT_TIMELIMIT,
#   RERUN_BASELINE=1 (no-cut arm only, no cut generation: --rounds=0 --bb_mode=1).
# Do not set them for the real run.

usage() {
  sed -n '2,24p' "$0" | sed 's/^# \{0,1\}//'
}

if [ ! -z "$VPC_DIR" ]; then
  export PROJ_DIR=${VPC_DIR}
fi
if [ -z "$PROJ_DIR" ]; then
  echo "Please define VPC_DIR (the root vpc dir). Exiting."
  exit 1
fi
if [ "$(uname)" == "Darwin" ]; then
  export PROJ_DIR=`realpath ${PROJ_DIR}`
else
  export PROJ_DIR=`realpath -s ${PROJ_DIR}`
fi
export VPC_DIR=${PROJ_DIR}

RESULTS_DIR=${PROJ_DIR}/results
INSTANCE_DIR=${HOME}/instances
SOL_DIR=${HOME}/solutions
MODE=${RERUN_MODE:-rerun28}
JOB_LIST="job_list_${MODE}.txt"
while getopts "o:i:s:l:h" opt; do
  case $opt in
    o) RESULTS_DIR=$OPTARG ;;
    i) INSTANCE_DIR=$OPTARG ;;
    s) SOL_DIR=$OPTARG ;;
    l) JOB_LIST=$OPTARG ;;
    h) usage; exit 0 ;;
    *) usage; exit 1 ;;
  esac
done
shift $((OPTIND-1))
if [ ! -z "$1" ]; then
  RESULTS_DIR=$1 # older usage: prepare_rerun.sh results_dir
fi
mkdir -p ${RESULTS_DIR}
RESULTS_DIR=$(cd ${RESULTS_DIR} && pwd)

PAIRS_FILE=${RERUN_PAIRS:-"${PROJ_DIR}/scripts/rerun28/pairs.csv"}
OPTFILE="${PROJ_DIR}/data/ip_obj.csv"
EXECUTABLE="${PROJ_DIR}/Release/vpc"
if [ ! -x "$EXECUTABLE" ]; then
  echo "*** WARNING: ${EXECUTABLE} not found; build it with 'make release' before running the job list."
fi

# Pre-registered settings: bb0bb (prepare_batch.sh) plus fresh seeds and 20 runs
SEED=7919
NUM_RUNS=${RERUN_NUM_RUNS:-20}
CUT_TIMELIMIT=${RERUN_CUT_TIMELIMIT:-3600}
PARAMS=" --optfile=${OPTFILE}"
PARAMS="$PARAMS -t ${CUT_TIMELIMIT}"
if [ "${RERUN_BASELINE:-0}" == "1" ]; then
  ROUNDS=0; BB_MODE=1 # no-cut arm only, skipping cut generation
else
  ROUNDS=1; BB_MODE=11
fi
PARAMS="$PARAMS --rounds=${ROUNDS}"
PARAMS="$PARAMS --bb_runs=${NUM_RUNS}"
PARAMS="$PARAMS --random_seed=${SEED}"
PARAMS="$PARAMS --bb_mode=${BB_MODE}"
# 8728 = gurobi (8) + user_cuts (16) + presolve_off (512) + use_best_bound (8192): the screen's 536 plus
# the cutoff at ip_obj + t, the bound stop at ip_obj - t (t = 1e-9 * max(1, |ip_obj|)) and the MIP start (--solfile)
BB_STRATEGY=${RERUN_BB_STRATEGY:-8728}
PARAMS="$PARAMS --bb_strategy=${BB_STRATEGY}"
PARAMS="$PARAMS --use_all_ones=1"
PARAMS="$PARAMS --use_iter_bilinear=1"
PARAMS="$PARAMS --use_disj_lb=1"
PARAMS="$PARAMS --use_tight_points=0"
PARAMS="$PARAMS --use_tight_rays=0"
PARAMS="$PARAMS --use_unit_vectors=0"
PARAMS="$PARAMS --gomory=-1"

STUB=`date +%F`
TOTAL_ERRORS=0
> $JOB_LIST
TMP_LIST=$(mktemp)

# pairs.csv columns: set,group,instance,path,disj_terms,bb_timelimit,...,est_hours (last)
TASK_ID=0
while IFS=, read -r SET GROUP INST RELPATH D BBTIME REST; do
  if [ "$SET" == "set" ] || [ -z "$SET" ]; then
    continue
  fi
  EST_HOURS=${REST##*,}
  TASK_ID=$((TASK_ID+1))
  CASE_NUM=`printf %02d $TASK_ID`
  OUT_DIR=${RESULTS_DIR}/$STUB/${MODE}/${CASE_NUM}_${INST}_d${D}

  # Solution file, as in prepare_batch.sh (Gurobi reads it as a MIP start when use_best_bound is on, as in 8728)
  arrIN=(${RELPATH//\// })
  arrIN[0]=""
  SOLFILE="$SOL_DIR"
  for entry in ${arrIN[@]}; do
    SOLFILE="${SOLFILE}/${entry}"
  done
  SOLFILE="${SOLFILE}_gurobi.mst.gz"
  if test -f "$SOLFILE"; then
    SOLPARAM="--solfile=${SOLFILE}"
  else
    SOLPARAM=""
  fi

  FILE=${INSTANCE_DIR}/${RELPATH}.mps
  if [ ! -f "$FILE" ] && [ ! -f "$FILE.gz" ] && [ ! -f "$FILE.bz2" ]; then
    echo "*** ERROR: $FILE(.gz/.bz2) does not exist; skipping ${INST}."
    TOTAL_ERRORS=$((TOTAL_ERRORS+1))
    continue
  fi

  if [ ! -x /usr/bin/time ]; then
    TIMECMD="nohup" # /usr/bin/time (GNU time) not installed; it only adds memory and CPU use to log.out
  elif [ $(uname) == "Darwin" ]; then
    TIMECMD="nohup /usr/bin/time"
  else
    TIMECMD="nohup /usr/bin/time -v"
  fi
  # If an earlier attempt of this job was cut off, its results file holds a partial row (the code writes the
  # parameters at the start and the rest at the end); move it aside so the new row starts on a clean file.
  CSV=${OUT_DIR}/vpc-rerun28.csv
  CMD="mkdir -p ${OUT_DIR}; if [ -f ${CSV} ]; then mv ${CSV} ${CSV}.prev.\$(date +%s); fi; ${TIMECMD} $EXECUTABLE -f ${FILE} --logfile=${CSV} $SOLPARAM $PARAMS --bb_timelimit=${BBTIME} -d${D} >> ${OUT_DIR}/log.out 2>&1"
  echo -e "${EST_HOURS}\t${CMD}" >> ${TMP_LIST}
done < ${PAIRS_FILE}

# Longest jobs first (estimated hours from the screen), so that the 7200 s pairs do not finish last.
# Within each job, both arms run on every seed, so the order of jobs does not affect the paired comparison.
sort -t$'\t' -k1,1gr ${TMP_LIST} | cut -f2- > ${JOB_LIST}
rm -f ${TMP_LIST}

echo "Done preparing ${JOB_LIST} with `wc -l < ${JOB_LIST}` jobs. Total errors: ${TOTAL_ERRORS}."
echo "Results will go to ${RESULTS_DIR}/${STUB}/${MODE}/."
echo "Run with:     ${PROJ_DIR}/scripts/rerun28/run_rerun.sh ${JOB_LIST}"
echo "Analyze with: python3 ${PROJ_DIR}/scripts/rerun28/analyze_rerun.py ${RESULTS_DIR}/${STUB}/${MODE}"
if [ ${TOTAL_ERRORS} -gt 0 ]; then
  exit 2
fi
