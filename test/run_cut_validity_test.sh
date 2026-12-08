#!/usr/bin/env bash
# Generate VPCs on miplib2/cracpb1 (which has a ranged row that is at its lower bound at the LP optimum; see issue #104)
# for several numbers of disjunctive terms, and check that no saved cut removes a known integer-feasible point.
#
# Usage: test/run_cut_validity_test.sh path/to/vpc path/to/test_cut_validity [extra vpc options]
# Run from the root vpc directory, or set VPC_DIR. Exits with a nonzero code if any check fails.
VPC_EXE=$1
CHECKER=$2
shift 2
if [ -z "$VPC_EXE" ] || [ -z "$CHECKER" ]; then
  echo "Usage: $0 path/to/vpc path/to/test_cut_validity [extra vpc options]"
  exit 2
fi
VPC_DIR=${VPC_DIR:-$(pwd)}
INSTANCE=${VPC_DIR}/data/instances/original/miplib2/cracpb1.mps.gz
POINTS=${VPC_DIR}/test/cracpb1_points.txt.gz
TMP_DIR=$(mktemp -d)
trap 'rm -rf "$TMP_DIR"' EXIT

num_failed=0
for d in 2 8 16 32 64; do
  CUTS=${TMP_DIR}/cracpb1_d${d}.txt.gz
  if ! "$VPC_EXE" -f "$INSTANCE" -d $d --rounds=1 --bb_runs=0 --save_cuts="$CUTS" --logfile="${TMP_DIR}/log.csv" "$@" > "${TMP_DIR}/out_d${d}.txt" 2>&1; then
    echo "cracpb1 d=$d: vpc failed (see output below)"
    tail -20 "${TMP_DIR}/out_d${d}.txt"
    num_failed=$((num_failed + 1))
    continue
  fi
  echo -n "cracpb1 d=$d: "
  "$CHECKER" "$INSTANCE" "$CUTS" "$POINTS" || num_failed=$((num_failed + 1))
done

if [ $num_failed -gt 0 ]; then
  echo "Cut validity test FAILED for $num_failed run(s)."
  exit 1
fi
echo "Cut validity test passed."
