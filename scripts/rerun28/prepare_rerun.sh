#!/usr/bin/env bash
# Prepare the job list for the pre-registered rerun of 28 (instance, disj_terms) pairs.
# See scripts/rerun28/README.md for the plan and for how to run the job list.
#
# Usage:
#   prepare_rerun.sh [-o results_dir] [-i instance_dir] [-s solution_dir] [-l job_list]
#   prepare_rerun.sh -S solgiven -p primary_dir [-o results_dir] [-i instance_dir] [-s solution_dir] [-l job_list] [-F]
#
#   -o  where results go (default: ${VPC_DIR}/results); each job writes to
#       <results_dir>/<date>/rerun28/NN_<instance>_d<d>/vpc-rerun28.csv and log.out there
#   -i  root of the instance tree (default: ${HOME}/instances); the pair's path in pairs.csv,
#       e.g. presolved_gurobi/miplib2017/prod1_presolved, is appended with .mps (or .mps.gz/.mps.bz2)
#   -s  root of the solution tree (default: ${HOME}/solutions), as in scripts/prepare_batch.sh
#   -l  name of the job list to write (default: job_list_rerun28.txt in the current directory)
#   -S  setup: primary (default; the pre-registered test) or solgiven (secondary: optimal solution given)
#   -p  solgiven only: the primary run's results folder, <results_dir>/<date>/rerun28, which holds the
#       job folders NN_<instance>_d<d>; each solgiven job loads the cuts that the primary job saved there
#   -F  solgiven only: write the job list even if check_solgiven.py flags a pair (see README)
#
# Writes one command per pair. Each command runs both arms (no cuts and VPCs, --bb_mode=11) on the
# same 20 seeds, with the bb0bb settings from scripts/prepare_batch.sh, except for:
#   --random_seed=7919 --bb_runs=20 (fresh seeds 7919*1, ..., 7919*20; bb0bb used 628*1, ..., 628*7)
#   --bb_timelimit taken from pairs.csv (7200 for neos-911970 and neos-911880, 3600 otherwise)
# Each primary job also saves its cuts (--save_cuts) to vpc-rerun28.cuts.gz in its folder, after generating
# them and before B&B; this does not change the run.
#
# The solgiven setup (secondary, see README "Second setup: optimal solution given") runs the same pairs and
# seeds with --bb_strategy=8728 (536 plus use_best_bound): Gurobi reads the pair's
# <solution_dir>/<collection>/<instance>_presolved_gurobi.mst.gz as a MIP start, discards solutions worse
# than the stored optimum from data/ip_obj.csv, and stops once its bound reaches it (both within
# 1e-9 * max(1, |stored|)). It loads the primary job's cuts (--load_cuts) instead of
# generating new ones, so both setups use the same cuts. It needs the primary run to have finished, every
# .mst file, and stored optima that check_solgiven.py does not flag; otherwise it writes no job list.
# Results go to <results_dir>/<date>/rerun28-solgiven/.
# The commands do not pin cores; run_rerun.sh does that (see README).
# Each command runs vpc under clock_log.sh, which logs the clock of the job's CPU every second to cpufreq.csv
# (and cpufreq_summary.csv) in the job folder, from a CPU that no job uses; it does not change the run (issue #153).
#
# For run_test.sh and baseline_check.sh only, these environment variables change the plan's settings:
#   RERUN_PAIRS (pairs file), RERUN_MODE (results subdirectory), RERUN_NUM_RUNS, RERUN_CUT_TIMELIMIT,
#   RERUN_BASELINE=1 (no-cut arm only, no cut generation: --rounds=0 --bb_mode=1 -d0).
# Do not set them for the real run.

usage() {
  sed -n '2,41p' "$0" | sed 's/^# \{0,1\}//'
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
JOB_LIST=""
SETUP=primary
PRIMARY_DIR=""
FORCE=0
while getopts "o:i:s:l:S:p:Fh" opt; do
  case $opt in
    o) RESULTS_DIR=$OPTARG ;;
    i) INSTANCE_DIR=$OPTARG ;;
    s) SOL_DIR=$OPTARG ;;
    l) JOB_LIST=$OPTARG ;;
    S) SETUP=$OPTARG ;;
    p) PRIMARY_DIR=$OPTARG ;;
    F) FORCE=1 ;;
    h) usage; exit 0 ;;
    *) usage; exit 1 ;;
  esac
done
if [ "$SETUP" == "solgiven" ]; then
  if [ "${RERUN_BASELINE:-0}" == "1" ]; then
    echo "*** ERROR: the baseline check is for the primary setup only."
    exit 1
  fi
  MODE="${MODE}-solgiven"
  if [ -z "$PRIMARY_DIR" ] || [ ! -d "$PRIMARY_DIR" ]; then
    echo "*** ERROR: -S solgiven needs -p with the primary run's results folder (<results_dir>/<date>/rerun28)."
    exit 1
  fi
  PRIMARY_DIR=$(cd ${PRIMARY_DIR} && pwd)
elif [ "$SETUP" != "primary" ]; then
  echo "*** ERROR: unknown setup -S ${SETUP} (use primary or solgiven)."
  exit 1
fi
if [ -z "$JOB_LIST" ]; then
  JOB_LIST="job_list_${MODE}.txt"
fi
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
  # No-cut arm only, skipping cut generation. The jobs also pass -d0 (below): with -d > 0 and no cuts,
  # runBBTests skips B&B entirely, no-cut arm included (BBHelper.cpp, num_bb_runs; issue #145)
  ROUNDS=0; BB_MODE=1
else
  ROUNDS=1; BB_MODE=11
fi
PARAMS="$PARAMS --rounds=${ROUNDS}"
PARAMS="$PARAMS --bb_runs=${NUM_RUNS}"
PARAMS="$PARAMS --random_seed=${SEED}"
PARAMS="$PARAMS --bb_mode=${BB_MODE}"
if [ "$SETUP" == "solgiven" ]; then
  BB_STRATEGY=8728 # 536 + use_best_bound (8192): MIP start from the .mst file; Cutoff and BestBdStop at the stored optimum +/- 1e-9*max(1,|z|)
else
  BB_STRATEGY=536
fi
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

  # Solution file, as in prepare_batch.sh (only read by Gurobi when use_best_bound is on, which 536 is not)
  arrIN=(${RELPATH//\// })
  arrIN[0]=""
  SOLFILE="$SOL_DIR"
  for entry in ${arrIN[@]}; do
    SOLFILE="${SOLFILE}/${entry}"
  done
  SOLFILE="${SOLFILE}_gurobi.mst.gz"
  if test -f "$SOLFILE"; then
    SOLPARAM="--solfile=${SOLFILE}"
  elif [ "$SETUP" == "solgiven" ]; then
    echo "*** ERROR: solution file ${SOLFILE} does not exist; the solgiven setup needs it for ${INST}."
    TOTAL_ERRORS=$((TOTAL_ERRORS+1))
    continue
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
  CUTPARAM=""
  PRECHECK=""
  if [ "$SETUP" == "solgiven" ]; then
    # Same cuts as the primary job of this pair (saved there with --save_cuts)
    CUTFILE=${PRIMARY_DIR}/${CASE_NUM}_${INST}_d${D}/vpc-rerun28.cuts.gz
    if [ ! -f "$CUTFILE" ]; then
      echo "*** ERROR: cut file ${CUTFILE} does not exist; run the primary job of ${INST} d${D} first (or check -p)."
      TOTAL_ERRORS=$((TOTAL_ERRORS+1))
      continue
    fi
    CUTPARAM="--load_cuts=${CUTFILE}"
    # Check again when the job starts, and fail it (with the reason in log.out) if a file has gone
    PRECHECK="for f in ${CUTFILE} ${SOLFILE}; do if [ ! -f \$f ]; then echo \"*** ERROR: \$f does not exist\" >> ${OUT_DIR}/log.out; exit 1; fi; done; "
  elif [ "${RERUN_BASELINE:-0}" != "1" ]; then
    # Keep the cuts, for the solgiven setup (and to have them); written before B&B, does not change the run
    CUTPARAM="--save_cuts=${OUT_DIR}/vpc-rerun28.cuts.gz"
  fi
  if [ "${RERUN_BASELINE:-0}" == "1" ]; then
    JOB_D=0 # see ROUNDS above; the folder keeps the pair's d, and compare_baseline.py matches by instance name
  else
    JOB_D=${D}
  fi
  CLOCKCMD="${PROJ_DIR}/scripts/rerun28/clock_log.sh ${OUT_DIR}/cpufreq.csv"
  CMD="mkdir -p ${OUT_DIR}; ${PRECHECK}if [ -f ${CSV} ]; then mv ${CSV} ${CSV}.prev.\$(date +%s); fi; ${CLOCKCMD} ${TIMECMD} $EXECUTABLE -f ${FILE} --logfile=${CSV} $SOLPARAM $CUTPARAM $PARAMS --bb_timelimit=${BBTIME} -d${JOB_D} >> ${OUT_DIR}/log.out 2>&1"
  echo -e "${EST_HOURS}\t${CMD}" >> ${TMP_LIST}
done < ${PAIRS_FILE}

# Longest jobs first (estimated hours from the screen), so that the 7200 s pairs do not finish last.
# Within each job, both arms run on every seed, so the order of jobs does not affect the paired comparison.
sort -t$'\t' -k1,1gr ${TMP_LIST} | cut -f2- > ${JOB_LIST}
rm -f ${TMP_LIST}

# Solgiven: check the stored optima and solution files (standard library only)
if [ "$SETUP" == "solgiven" ]; then
  echo "=== Checking stored optima and solution files for the solgiven setup"
  python3 ${PROJ_DIR}/scripts/rerun28/check_solgiven.py --pairs ${PAIRS_FILE} --ip-obj ${OPTFILE} \
    --instance-dir ${INSTANCE_DIR} --solution-dir ${SOL_DIR}
  CHECK=$?
  if [ $CHECK -ne 0 ]; then
    if [ $FORCE -eq 1 ] && [ $CHECK -eq 3 ]; then
      echo "*** WARNING: check_solgiven.py flagged pairs (above); writing the job list anyway because of -F."
    else
      echo "*** ERROR: check_solgiven.py flagged pairs or failed (above); fix them, or use -F to go on anyway (flags only)."
      TOTAL_ERRORS=$((TOTAL_ERRORS+1))
    fi
  fi
fi

if [ ${TOTAL_ERRORS} -gt 0 ] && [ "$SETUP" == "solgiven" ]; then
  > ${JOB_LIST} # no partial job list for the secondary setup: every pair or none
fi
echo "Done preparing ${JOB_LIST} with `wc -l < ${JOB_LIST}` jobs. Total errors: ${TOTAL_ERRORS}."
echo "Results will go to ${RESULTS_DIR}/${STUB}/${MODE}/."
echo "Run with:     ${PROJ_DIR}/scripts/rerun28/run_rerun.sh ${JOB_LIST}"
if [ "$SETUP" == "solgiven" ]; then
  echo "Analyze with: python3 ${PROJ_DIR}/scripts/rerun28/analyze_rerun.py ${RESULTS_DIR}/${STUB}/${MODE} --setup solgiven --primary ${PRIMARY_DIR}"
else
  echo "Analyze with: python3 ${PROJ_DIR}/scripts/rerun28/analyze_rerun.py ${RESULTS_DIR}/${STUB}/${MODE}"
fi
if [ ${TOTAL_ERRORS} -gt 0 ]; then
  exit 2
fi
