#!/usr/bin/env bash
# Quick end-to-end check of the rerun setup before launching the full job list.
# Runs 5 short jobs (about 2-5 minutes in total with 5 CPUs) with the rerun's settings, except
# 2 seeds instead of 20 and shorter time limits, then checks the output and runs the analysis on it.
#
# Usage:
#   run_test.sh [-o test_results_dir] [-i instance_dir] [-s solution_dir] [-c cores] [-j jobs]
#
#   -o  where the test results go (default: ${VPC_DIR}/results/rerun28-test)
#   -i, -s  as in prepare_rerun.sh (defaults: ${HOME}/instances, ${HOME}/solutions)
#   -c, -j  as in run_rerun.sh (default here: -c 0,2,4,6,8, one hardware thread on each of 5 P-cores
#       of an i9-13900K)
#
# The test jobs (pairs_test.csv):
#   prod1 d32, seymour1 d4 (faster set), mik-250-1-100-1 d32, lrn d2 (slower set): 2 seeds, 600 s limit
#   prod1 d2 with a 5 s B&B limit, to exercise the time-limit path
# It checks that each job wrote a results row and B&B times for both arms, that Gurobi ran,
# that VPCs were generated, that the build uses Gurobi 14, and it lists any errors or warnings from the logs.

usage() {
  sed -n '2,19p' "$0" | sed 's/^# \{0,1\}//'
}

if [ -z "$VPC_DIR" ]; then
  echo "Please define VPC_DIR (the root vpc dir). Exiting."
  exit 1
fi
HERE=$(cd "$(dirname "$0")" && pwd)

OUT=${VPC_DIR}/results/rerun28-test
INST_ARG=""
SOL_ARG=""
CORES="0,2,4,6,8"
JOBS_ARG=""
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

if [ ! -x "${VPC_DIR}/Release/vpc" ]; then
  echo "*** ERROR: ${VPC_DIR}/Release/vpc not found. Build it first (make release, with USE_GUROBI=1)."
  exit 1
fi

# Settings that differ from the plan, for this test only
export RERUN_PAIRS=${HERE}/pairs_test.csv
export RERUN_MODE=rerun28-test
export RERUN_NUM_RUNS=2
export RERUN_CUT_TIMELIMIT=600

JOB_LIST=${OUT}/job_list_rerun28-test.txt
rm -f ${JOB_LIST}.joblog
echo "=== Preparing test job list"
${HERE}/prepare_rerun.sh -o ${OUT} -l ${JOB_LIST} ${INST_ARG} ${SOL_ARG}
if [ $? -ne 0 ]; then
  echo "*** ERROR: prepare_rerun.sh reported errors (missing instances?). Fix those before the full run."
  exit 1
fi
RES_DIR=${OUT}/`date +%F`/rerun28-test
rm -rf ${RES_DIR} # start clean if the test was run earlier today

echo "=== Running test jobs"
START=`date +%s`
${HERE}/run_rerun.sh -c ${CORES} ${JOBS_ARG} ${JOB_LIST}
echo "Test jobs took $(( `date +%s` - START )) s."

echo "=== Checking output in ${RES_DIR}"
FAIL=0
for d in ${RES_DIR}/*/; do
  name=$(basename $d)
  csv=${d}vpc-rerun28.csv
  log=${d}log.out
  msg=""
  if [ ! -f "$csv" ] || [ `wc -l < $csv` -lt 3 ]; then
    msg="$msg no results row;"
    FAIL=1
  fi
  if ! grep -q "Running B&B with Gurobi" $log 2>/dev/null; then
    msg="$msg Gurobi B&B did not run (is the build using USE_GUROBI=1?);"
    FAIL=1
  fi
  # vpc prints "Gurobi Version: <major>.<minor><technical>" at the end of the run (e.g., 14.01 for 14.0.1)
  if [ -f "$log" ] && ! grep -q "^Gurobi Version: 14\." $log; then
    msg="$msg not built with Gurobi 14 ($(grep -m1 '^Gurobi Version:' $log || echo 'no Gurobi Version line: vpc did not finish, or was built without Gurobi'));"
    FAIL=1
  fi
  if grep -q "\*\*\* ERROR" $log 2>/dev/null; then
    msg="$msg errors in log.out:"$'\n'"$(grep '\*\*\* ERROR' $log | head -3)"
    FAIL=1
  fi
  nwarn=$(grep -c "\*\*\* WARNING" $log 2>/dev/null)
  if [ "${nwarn:-0}" -gt 0 ]; then
    msg="$msg ${nwarn} warnings in log.out (listed below);"
  fi
  echo "${name}: ${msg:- ok}"
  if [ "${nwarn:-0}" -gt 0 ]; then
    grep "\*\*\* WARNING" $log | sort | uniq -c | head -5 | sed 's/^/    /'
  fi
done

missing_py=$(python3 -c 'import importlib.util as u; print(" ".join(m for m in ("numpy", "pandas", "scipy") if u.find_spec(m) is None))')
if [ -n "$missing_py" ]; then
  echo "*** ERROR: analyze_rerun.py needs the Python packages numpy, pandas and scipy; missing: ${missing_py}."
  echo "    Install them, e.g., python3 -m pip install --user -r ${HERE}/requirements.txt (or in a venv, or the distro's python3-numpy,"
  echo "    python3-pandas and python3-scipy), then run this test again."
  FAIL=1
fi

if [ -z "$missing_py" ]; then
  echo "=== Analysis on the test output (p-values mean nothing with 2 seeds; check that times and cuts are filled in)"
  python3 ${HERE}/analyze_rerun.py ${RES_DIR} --pairs ${RERUN_PAIRS} --out ${OUT}/rerun28-test_results.csv || FAIL=1
fi

if [ $FAIL -eq 0 ]; then
  echo "=== Test passed. Expect the notes column to show bb_runs=2 and the test time limits; that is the test setup."
  echo "    The time-limit job (prod1 d2, 5 s) should show timeouts; if Gurobi had no solution at 5 s, its log has"
  echo "    the warning 'No feasible solution found before stopping', and the job still wrote its row."
else
  echo "=== Test FAILED; see the messages above and the log.out files under ${RES_DIR}."
fi
exit $FAIL
