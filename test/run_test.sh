#!/usr/bin/env bash
# Test vpc on test/bm23.mps.gz.
#
# Usage:
#   run_test.sh [-r] [vpc options]
#   run_test.sh -e [-B strategy] [-c cpus]
#
#   (no -e)  run vpc once on bm23 with -d 2 and the stored optimum (--optfile); any further arguments are
#            passed to vpc and override these, e.g., run_test.sh --bb_runs=1 --bb_mode=11 --bb_strategy=530
#            (Cbc; 532 is CPLEX and 536 is Gurobi)
#   -r       use the Release build (default: Debug)
#   -e       end-to-end test of scripts/prepare_run.sh and scripts/run_experiments.sh with the Release build:
#            two short bm23 jobs (mode bb0bb, d = 2 and 4, 2 seeds) with solutions given
#            (test/bm23_gurobi.mst.gz), saving their cuts, then the same two jobs again loading those cuts;
#            it checks that each job wrote its results row, ran B&B with use_best_bound on both arms, saved or
#            loaded its cuts, and logged no errors. Output goes to a new folder under ${TMPDIR:-/tmp}, which
#            the test prints.
#   -B n     with -e: the B&B strategy before solutions given is added (default: 536, Gurobi; 530 for Cbc)
#   -c list  with -e: the CPUs for run_experiments.sh (default: the first CPU this script may use; none for
#            no pinning)
#
# VPC_DIR defaults to the repository that holds this script.

usage() {
  sed -n '2,22p' "$0" | sed 's/^# \{0,1\}//'
}

if [ -z "$VPC_DIR" ]; then
  VPC_DIR=$(cd "$(dirname "$0")/.." && pwd)
fi
export VPC_DIR

BUILD=Debug
E2E=0
STRATEGY_ARG=""
CORES=""
while [ $# -gt 0 ]; do
  case $1 in
    -r) BUILD=Release; shift ;;
    -e) E2E=1; shift ;;
    -B|-c)
      if [ $# -lt 2 ]; then
        echo "*** ERROR: $1 needs a value."
        exit 1
      fi
      if [ "$1" == "-B" ]; then STRATEGY_ARG="-B $2"; else CORES=$2; fi
      shift 2 ;;
    -h) usage; exit 0 ;;
    *) break ;;
  esac
done

if [ $E2E -eq 0 ]; then
  if [ -n "$STRATEGY_ARG" ] || [ -n "$CORES" ]; then
    echo "*** ERROR: -B and -c are for the end-to-end test (-e)."
    exit 1
  fi
  ${VPC_DIR}/${BUILD}/vpc -f ${VPC_DIR}/test/bm23.mps.gz -d 2 --optfile=${VPC_DIR}/data/ip_obj.csv "$@"
  exit $?
fi

#### End-to-end test
if [ $# -gt 0 ]; then
  echo "*** ERROR: the end-to-end test (-e) takes no vpc options ($*)."
  exit 1
fi
if [ ! -x "${VPC_DIR}/Release/vpc" ]; then
  echo "*** ERROR: ${VPC_DIR}/Release/vpc not found. Build it first (make release)."
  exit 1
fi
if [ -z "$CORES" ]; then
  if command -v taskset > /dev/null; then
    CORES=$(taskset -cp $$ | sed 's/.*: //' | cut -d, -f1 | cut -d- -f1)
  else
    CORES=none
  fi
fi
if [ "$CORES" == "none" ]; then
  RUN_ARGS="-c none -j 1"
else
  RUN_ARGS="-c ${CORES}"
fi

OUT=$(mktemp -d "${TMPDIR:-/tmp}/vpc-run-test.XXXXXX")
echo "=== End-to-end test; output in ${OUT}"
LIST=${OUT}/bm23.test
printf "# Two jobs on bm23 (one per line, each with its own -d)\nbm23,-d 2\nbm23,-d 4\n" > ${LIST}
TEST_PARAMS="-t 60 --bb_runs=2 --bb_timelimit=60"

# check_jobs DIR PART: checks each job folder in DIR; sets CHECK_FAIL=1 on a problem
check_jobs() {
  CHECK_FAIL=0
  local n=0 d
  for d in $1/*/; do
    if [ ! -d "$d" ]; then continue; fi
    n=$((n+1))
    local name=$(basename $d) csv=${d}vpc-bb0bb.csv log=${d}log.out msg=""
    if [ ! -f "$csv" ] || [ `wc -l < $csv` -lt 3 ]; then
      msg="$msg no results row;"
    fi
    local nbb=$(grep -c "Running B&B with" $log 2>/dev/null)
    if [ "${nbb:-0}" -lt 4 ]; then
      msg="$msg ${nbb:-0} B&B runs instead of 4 (2 seeds, 2 arms);"
    fi
    local s
    for s in $(grep -o "Running B&B with .*Strategy: [0-9]*" $log 2>/dev/null | awk '{print $NF}' | sort -u); do
      if [ $(( s & 8192 )) -eq 0 ]; then
        msg="$msg strategy ${s} without use_best_bound (8192);"
      fi
    done
    if [ "$2" == "save" ] && [ ! -s "${d}vpc-bb0bb.cuts.gz" ]; then
      msg="$msg no saved cuts;"
    fi
    if [ "$2" == "load" ] && ! grep -q "Loaded .* round(s) of cuts" $log 2>/dev/null; then
      msg="$msg did not load the saved cuts;"
    fi
    if grep -q "\*\*\* ERROR" $log 2>/dev/null; then
      msg="$msg errors in log.out:"$'\n'"$(grep '\*\*\* ERROR' $log | head -3)"
    fi
    if [ -n "$msg" ]; then CHECK_FAIL=1; fi
    echo "  ${name}: ${msg:- ok}"
  done
  if [ $n -ne 2 ]; then
    echo "  *** ERROR: ${n} job folders instead of 2 in $1."
    CHECK_FAIL=1
  fi
}

FAIL=0
DAY=$(date +%F)  # once, so that a run past midnight still finds part 1's folder
for PART in save load; do
  if [ $PART == save ]; then
    echo "=== Part 1: generate the cuts and save them"
    CUT_ARG="-C"
  else
    echo "=== Part 2: load the cuts saved in part 1"
    CUT_ARG="-p ${OUT}/save/${DAY}/bb0bb"
  fi
  RES=${OUT}/${PART}
  JOB_LIST=${OUT}/job_list_${PART}.txt
  ${VPC_DIR}/scripts/prepare_run.sh -i ${VPC_DIR}/test -s ${VPC_DIR}/test -l ${JOB_LIST} ${STRATEGY_ARG} ${CUT_ARG} -k \
    -x "${TEST_PARAMS}" ${LIST} ${RES} bb0bb
  if [ $? -ne 0 ]; then
    echo "*** ERROR: prepare_run.sh reported errors (above)."
    FAIL=1
    break
  fi
  ${VPC_DIR}/scripts/run_experiments.sh ${RUN_ARGS} ${JOB_LIST}
  echo "=== Checking the jobs of part ${PART}"
  check_jobs ${RES}/${DAY}/bb0bb ${PART}
  if [ $CHECK_FAIL -ne 0 ]; then
    FAIL=1
    break
  fi
done

if [ $FAIL -eq 0 ]; then
  echo "=== Test passed."
  exit 0
fi
echo "=== Test FAILED; see the messages above and the log.out files under ${OUT}."
exit 1
