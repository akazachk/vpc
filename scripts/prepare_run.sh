#!/usr/bin/env bash
# Prepare a list of vpc jobs, one command per line, to run with scripts/run_experiments.sh.
#
# Usage:
#   prepare_run.sh [options] [instance_list] [results_dir] [mode]
#
#   instance_list  one instance per line, as a path relative to the instance directory (-i), without the
#       extension, e.g., presolved_gurobi/miplib2017/prod1_presolved; the instance file may be .mps, .mps.gz
#       or .mps.bz2. Empty lines and lines starting with # are skipped. After a comma, a line may give vpc
#       parameters for that instance only, e.g.,
#         presolved_gurobi/miplib2017/neos-911970_presolved,--bb_timelimit=7200
#       If these include -d (or --disj_terms), that line gets one job with that number of terms, instead of
#       one job for each depth of the mode. Default list: data/experiments/original.test (mode preprocess),
#       gmic.test (mode gmic), or presolved.test (other modes).
#   results_dir  where results go (default: ${VPC_DIR}/results); each job writes vpc-<mode>.csv and log.out
#       in <results_dir>/<date>/<mode>/NN_<instance>_d<d>/
#   mode  test, preprocess (default), bb, bb0, bb0bb, disjset, gmic, rounds or sparse (settings below)
#
# Options:
#   -i dir    root of the instance tree (default: ${HOME}/instances)
#   -s dir    root of the solution tree (default: ${HOME}/solutions); the solution of instance
#             <set>/<collection>/<name> is <dir>/<collection>/<name>_gurobi.mst(.gz) (the first part of the
#             path is dropped, as scripts/move_preprocessed.sh saves them)
#   -l file   the job list to write (default: job_list_<mode>.txt in the current directory)
#   -x "..."  vpc parameters for every job, after the mode's, e.g., -x "--random_seed=7919 --bb_runs=20"
#   -B n      the B&B strategy (--bb_strategy) before "solutions given" is added (default: 536, Gurobi;
#             530 is Cbc and 532 is CPLEX)
#   -N        no solutions given: use the strategy of -B as it is, and pass the solution file only if it exists
#   -C        each job saves its cuts to vpc-<mode>.cuts.gz in its folder (--save_cuts; written after cut
#             generation and before B&B, so it does not change the run)
#   -p dir    each job loads the cuts that an earlier run saved with -C (--load_cuts) instead of generating
#             new ones; dir is that run's <results_dir>/<date>/<mode> folder, and the job loads the cuts in
#             the folder with the same instance and d
#   -k        keep the jobs in the order of the instance list (default: shuffle them)
#   -F        write the job list even if an instance, solution or cut file is missing (with solutions given,
#             the default is to write no job list then, so that all instances run in the same setup)
#   -h        print this help
#
# Solutions given (the default): in the modes that run B&B (bb, bb0, bb0bb, disjset, rounds, sparse),
# use_best_bound (8192) is added to the strategy (536 becomes 8728, 530 becomes 8722), and each job gets the
# instance's solution file (--solfile). The B&B solver then gets the solution as a MIP start, a cutoff at the
# stored optimum from data/ip_obj.csv and a bound stop at it. An instance without a solution file is skipped
# and counted as an error; use -N to run without solutions. Mode preprocess uses the strategy of -B.
# Check the solution files and the stored optima before a run: a stored optimum better than the true one cuts
# off every solution, and the runs end with no solution (the CUTOFF_NO_SOL columns).
# Set -d and the strategy with the mode, -B and -N, not with -x or a line's options: the script refuses them there.
#
# A job that is run again (run_experiments.sh -r) first moves its earlier, possibly partial, results file
# aside to vpc-<mode>.csv.prev.<time>. The commands do not pin cores; run_experiments.sh does that.
# The script exits with status 2 if any instance (or cut or solution file) was missing.

usage() {
  sed -n '2,51p' "$0" | sed 's/^# \{0,1\}//'
}

if [ -n "$VPC_DIR" ]; then
  PROJ_DIR=${VPC_DIR}
fi
if [ -z "$PROJ_DIR" ]; then
  echo "*** ERROR: define VPC_DIR (the root directory of the vpc repository)."
  exit 1
fi
if [ "$(uname)" == "Darwin" ]; then
  PROJ_DIR=`realpath ${PROJ_DIR}`
else
  PROJ_DIR=`realpath -s ${PROJ_DIR}`
fi
export VPC_DIR=${PROJ_DIR}

INSTANCE_DIR=${HOME}/instances
SOL_DIR=${HOME}/solutions
JOB_LIST=""
EXTRA=""
BASE_STRATEGY=536
SOLGIVEN=1
SAVE_CUTS=0
PREV_DIR=""
SHUFFLE=1
FORCE=0
while getopts "i:s:l:x:B:NCp:kFh" opt; do
  case $opt in
    i) INSTANCE_DIR=$OPTARG ;;
    s) SOL_DIR=$OPTARG ;;
    l) JOB_LIST=$OPTARG ;;
    x) EXTRA=$OPTARG ;;
    B) BASE_STRATEGY=$OPTARG ;;
    N) SOLGIVEN=0 ;;
    C) SAVE_CUTS=1 ;;
    p) PREV_DIR=$OPTARG ;;
    k) SHUFFLE=0 ;;
    F) FORCE=1 ;;
    h) usage; exit 0 ;;
    *) usage; exit 1 ;;
  esac
done
shift $((OPTIND-1))

INSTANCE_LIST_DIR=${PROJ_DIR}/data/experiments
RESULTS_DIR=${PROJ_DIR}/results
MODE=preprocess
INSTANCE_LIST=""
if [ -n "$1" ]; then INSTANCE_LIST=$1; fi
if [ -n "$2" ]; then RESULTS_DIR=$2; fi
if [ -n "$3" ]; then MODE=$3; fi
if [ -n "$4" ]; then
  echo "*** ERROR: too many arguments (${4} ...); give the options before the instance list."
  exit 1
fi
# -d and the strategy are set by the mode, -B and -N; in -x they would make the job folders' names
# (and the strategy that goes with the solution file) wrong
OPT_RE='(^|[[:space:]])(-d|--disj_terms|--bb_strategy|--use_best_bound)([=[:space:]0-9]|$)'
if [[ $EXTRA =~ $OPT_RE ]]; then
  echo "*** ERROR: -x may not set ${BASH_REMATCH[2]}; use the mode (or a line's -d), -B or -N."
  exit 1
fi
# The jobs may run from another folder, so use absolute paths
INSTANCE_DIR=$(realpath -m "${INSTANCE_DIR}")
SOL_DIR=$(realpath -m "${SOL_DIR}")
if [ -z "$INSTANCE_LIST" ]; then
  if [ "$MODE" == preprocess ]; then
    INSTANCE_LIST="${INSTANCE_LIST_DIR}/original.test"
  elif [ "$MODE" == gmic ]; then
    INSTANCE_LIST="${INSTANCE_LIST_DIR}/gmic.test"
  else
    INSTANCE_LIST="${INSTANCE_LIST_DIR}/presolved.test"
  fi
fi
if [ ! -f "$INSTANCE_LIST" ]; then
  echo "*** ERROR: instance list ${INSTANCE_LIST} does not exist."
  exit 1
fi
if ! [[ $BASE_STRATEGY =~ ^[0-9]+$ ]]; then
  echo "*** ERROR: -B ${BASE_STRATEGY} is not a number."
  exit 1
fi
if [ $SAVE_CUTS -eq 1 ] && [ -n "$PREV_DIR" ]; then
  echo "*** ERROR: use -C (save cuts) or -p (load cuts), not both."
  exit 1
fi
if [ -n "$PREV_DIR" ]; then
  if [ ! -d "$PREV_DIR" ]; then
    echo "*** ERROR: -p ${PREV_DIR} is not a folder."
    exit 1
  fi
  PREV_DIR=$(cd ${PREV_DIR} && pwd)
fi
if [ -z "$JOB_LIST" ]; then
  JOB_LIST="job_list_${MODE}.txt"
fi
mkdir -p ${RESULTS_DIR}
RESULTS_DIR=$(cd ${RESULTS_DIR} && pwd)

OPTFILE="${PROJ_DIR}/data/ip_obj.csv"
EXECUTABLE="${PROJ_DIR}/Release/vpc"
if [ ! -x "$EXECUTABLE" ]; then
  echo "*** WARNING: ${EXECUTABLE} not found; build it with 'make release' before running the job list."
fi

# Settings of each mode
# --bb_mode={0,1,10,11}: which branch-and-bound experiments to run (ones = no cuts, tens = vpcs)
RUNS_BB=1 # whether the mode runs B&B (and so gets solutions given)
PARAMS=" --optfile=${OPTFILE}"
VPC_BB_PARAMS="--use_all_ones=1 --use_iter_bilinear=1 --use_disj_lb=1 --use_tight_points=0 --use_tight_rays=0 --use_unit_vectors=0"
if [ "$MODE" == bb ]; then
  depthList=(2 4 8 16 32 64)
  PARAMS="$PARAMS -t 3600 --rounds=1 --bb_mode=10 --bb_runs=7 --bb_timelimit=3600 ${VPC_BB_PARAMS} --gomory=-1"
elif [ "$MODE" == bb0 ]; then
  depthList=(0)
  PARAMS="$PARAMS -t 3600 --rounds=1 --bb_runs=7 --bb_mode=001 --bb_timelimit=3600 --gomory=-1"
elif [ "$MODE" == bb0bb ]; then
  depthList=(2 4 8 16 32 64)
  PARAMS="$PARAMS -t 3600 --rounds=1 --bb_runs=7 --bb_mode=11 --bb_timelimit=3600 ${VPC_BB_PARAMS} --gomory=-1"
elif [ "$MODE" == disjset ]; then
  depthList=(0)
  PARAMS="$PARAMS -t 3600 --rounds=1 --bb_runs=7 --bb_mode=11 --bb_timelimit=3600 ${VPC_BB_PARAMS} --gomory=-1"
  PARAMS="$PARAMS --mode=4 --disj_options=\"2:4:8:16:32:64\""
elif [ "$MODE" == preprocess ]; then
  depthList=(0)
  RUNS_BB=0 # runs B&B, but to presolve and solve the instance, not to test cuts
  PARAMS="$PARAMS -t 7200 --preprocess=1 --bb_runs=1 --bb_mode=001 --bb_strategy=${BASE_STRATEGY} --bb_timelimit=7200 --temp=32"
elif [ "$MODE" == gmic ]; then
  depthList=(0)
  RUNS_BB=0
  PARAMS="$PARAMS --timelimit=1800 --rounds=100 --gomory=1 --temp=16 -v0"
elif [ "$MODE" == rounds ]; then
  depthList=(0)
  # temp=16: print bound by round
  PARAMS="$PARAMS --mode=4 --disj_options=\"2:4:8:16:32:64\" --rounds=2 --cutlimit=-2 --timelimit=3600 --temp=16 --gomory=-1 -v0"
  PARAMS="$PARAMS --bb_mode=11 --bb_runs=7 --bb_timelimit=3600 ${VPC_BB_PARAMS}"
elif [ "$MODE" == sparse ]; then
  depthList=(0)
  PARAMS="$PARAMS --rounds=1 --mode=4 --disj_options=\"2:4:8:16:32:64\" --cutlimit=-2 --timelimit=3600 --max_support_rel=0.25 --gomory=-1 -v0"
  PARAMS="$PARAMS --bb_mode=11 --bb_runs=7 --bb_timelimit=3600 ${VPC_BB_PARAMS}"
elif [ "$MODE" == test ]; then
  depthList=(2)
  RUNS_BB=0
else
  echo "*** ERROR: mode ${MODE} not recognized."
  exit 1
fi
if [ $RUNS_BB -eq 1 ]; then
  if [ $SOLGIVEN -eq 1 ]; then
    STRATEGY=$(( BASE_STRATEGY | 8192 )) # use_best_bound
  else
    STRATEGY=${BASE_STRATEGY}
  fi
  PARAMS="$PARAMS --bb_strategy=${STRATEGY}"
else
  SOLGIVEN=0
fi

if [ ! -x /usr/bin/time ]; then
  TIMECMD="nohup" # GNU time not installed; it only adds memory and CPU use to log.out
elif [ "$(uname)" == "Darwin" ]; then
  TIMECMD="nohup /usr/bin/time"
else
  TIMECMD="nohup /usr/bin/time -v"
fi

# Width of the job number in the folder names
NUM_LINES=$(grep -v -e '^[[:space:]]*$' -e '^#' ${INSTANCE_LIST} | wc -l)
NUM_DIGITS=$(( NUM_LINES * ${#depthList[@]} ))
NUM_DIGITS=${#NUM_DIGITS}
if [ $NUM_DIGITS -lt 2 ]; then NUM_DIGITS=2; fi

STUB=`date +%F`
CSV_NAME=vpc-${MODE}.csv
TASK_ID=0
TOTAL_ERRORS=0
TMP_LIST=$(mktemp)
while IFS= read -r line || [ -n "$line" ]; do
  # Skip empty lines and comments
  if [[ $line =~ ^[[:space:]]*$ ]] || [ "${line:0:1}" == '#' ]; then
    continue
  fi
  RELPATH=${line%%,*}
  RELPATH=$(echo ${RELPATH}) # trim spaces
  LINE_PARAMS=""
  if [[ $line == *,* ]]; then
    LINE_PARAMS=${line#*,}
  fi
  INST=$(basename ${RELPATH})
  LINE_RE='(^|[[:space:]])(--bb_strategy|--use_best_bound)([=[:space:]]|$)'
  if [[ $LINE_PARAMS =~ $LINE_RE ]]; then
    echo "*** ERROR: the options of ${RELPATH} may not set ${BASH_REMATCH[2]} (use -B or -N); skipping it."
    TOTAL_ERRORS=$((TOTAL_ERRORS+1))
    continue
  fi

  FILE=${INSTANCE_DIR}/${RELPATH}.mps
  if [ ! -f "$FILE" ] && [ ! -f "$FILE.gz" ] && [ ! -f "$FILE.bz2" ]; then
    echo "*** ERROR: $FILE(.gz/.bz2) does not exist; skipping ${INST}."
    TOTAL_ERRORS=$((TOTAL_ERRORS+1))
    continue
  fi

  # The solution tree drops the first part of the path (e.g., presolved_gurobi/), as in move_preprocessed.sh
  if [[ $RELPATH == */* ]]; then
    SOLFILE=${SOL_DIR}/${RELPATH#*/}_gurobi.mst.gz
  else
    SOLFILE=${SOL_DIR}/${RELPATH}_gurobi.mst.gz
  fi
  if [ ! -f "$SOLFILE" ] && [ -f "${SOLFILE%.gz}" ]; then
    SOLFILE=${SOLFILE%.gz}
  fi
  SOLPARAM=""
  if [ -f "$SOLFILE" ]; then
    SOLPARAM="--solfile=${SOLFILE}"
  elif [ $SOLGIVEN -eq 1 ]; then
    echo "*** ERROR: solution file ${SOLFILE} does not exist; skipping ${INST} (use -N to run without solutions)."
    TOTAL_ERRORS=$((TOTAL_ERRORS+1))
    continue
  fi
  if [ $SOLGIVEN -eq 1 ] && ! grep -q "^${INST}," ${OPTFILE}; then
    echo "*** WARNING: ${INST} has no stored optimum in ${OPTFILE}; its jobs get the MIP start but no cutoff or bound stop."
  fi

  # A line that sets -d gets one job with that d
  if [[ " $LINE_PARAMS" =~ [[:space:]](-d[[:space:]]*|--disj_terms[=[:space:]]+)([0-9]+) ]]; then
    LINE_DEPTHS=(${BASH_REMATCH[2]})
  else
    LINE_DEPTHS=(${depthList[@]})
  fi

  for d in ${LINE_DEPTHS[@]}; do
    TASK_ID=$((TASK_ID+1))
    CASE_NUM=`printf %0${NUM_DIGITS}d $TASK_ID`
    OUT_DIR=${RESULTS_DIR}/${STUB}/${MODE}/${CASE_NUM}_${INST}_d${d}
    CSV=${OUT_DIR}/${CSV_NAME}

    CUTPARAM=""
    PRECHECK=""
    if [ $SAVE_CUTS -eq 1 ]; then
      CUTPARAM="--save_cuts=${OUT_DIR}/vpc-${MODE}.cuts.gz"
    elif [ -n "$PREV_DIR" ]; then
      PREV_JOB=()
      for f in ${PREV_DIR}/[0-9]*_${INST}_d${d}; do
        # Exactly NN_<instance>_d<d>, not another instance whose name ends in _<instance>
        if [ -d "$f" ] && [[ $(basename "$f") =~ ^[0-9]+_${INST//./\.}_d${d}$ ]]; then
          PREV_JOB+=("$f")
        fi
      done
      CUTFILE=""
      if [ ${#PREV_JOB[@]} -eq 1 ]; then
        CUTFILE=( $(ls ${PREV_JOB[0]}/vpc-*.cuts.gz 2>/dev/null) )
      fi
      if [ ${#PREV_JOB[@]} -ne 1 ] || [ ${#CUTFILE[@]} -ne 1 ]; then
        echo "*** ERROR: no single cut file ${PREV_DIR}/NN_${INST}_d${d}/vpc-*.cuts.gz (found ${#PREV_JOB[@]} folders); skipping ${INST} d${d}."
        TOTAL_ERRORS=$((TOTAL_ERRORS+1))
        continue
      fi
      CUTPARAM="--load_cuts=${CUTFILE[0]}"
      # Check again when the job starts, and fail it (with the reason in log.out) if the file has gone
      PRECHECK="if [ ! -f ${CUTFILE[0]} ]; then echo \"*** ERROR: ${CUTFILE[0]} does not exist\" >> ${OUT_DIR}/log.out; exit 1; fi; "
    fi

    # Later parameters override earlier ones: the mode's, then -d, then -x, then the line's
    CMD="mkdir -p ${OUT_DIR}; ${PRECHECK}if [ -f ${CSV} ]; then mv ${CSV} ${CSV}.prev.\$(date +%s); fi; "
    CMD="${CMD}${TIMECMD} ${EXECUTABLE} -f ${FILE} --logfile=${CSV} ${SOLPARAM} ${CUTPARAM}${PARAMS} -d${d}"
    if [ -n "$EXTRA" ]; then CMD="${CMD} ${EXTRA}"; fi
    if [ -n "$LINE_PARAMS" ]; then CMD="${CMD} ${LINE_PARAMS}"; fi
    CMD="${CMD} >> ${OUT_DIR}/log.out 2>&1"
    echo "${CMD}" >> ${TMP_LIST}
  done
done < ${INSTANCE_LIST}

# Shuffle the jobs, so that their order does not affect the performance
if [ ${TOTAL_ERRORS} -gt 0 ] && [ $SOLGIVEN -eq 1 ] && [ $FORCE -eq 0 ]; then
  echo "*** ERROR: with solutions given, no job list is written while files are missing (above); fix them, or use -F."
  > ${TMP_LIST}
fi
if [ $SHUFFLE -eq 1 ]; then
  if [ "$(uname)" == "Darwin" ]; then
    sort -R ${TMP_LIST} > ${JOB_LIST}
  else
    shuf ${TMP_LIST} > ${JOB_LIST}
  fi
else
  cat ${TMP_LIST} > ${JOB_LIST}
fi
rm -f ${TMP_LIST}

echo "Done preparing ${JOB_LIST} with `wc -l < ${JOB_LIST}` jobs. Total errors: ${TOTAL_ERRORS}."
echo "Results will go to ${RESULTS_DIR}/${STUB}/${MODE}/."
echo "Run with: ${PROJ_DIR}/scripts/run_experiments.sh ${JOB_LIST}"
if [ ${TOTAL_ERRORS} -gt 0 ]; then
  exit 2
fi
