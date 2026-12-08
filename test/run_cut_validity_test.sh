#!/usr/bin/env bash
# Check VPCs on instances with ranged rows (issue #104):
#  1. miplib2/cracpb1, whose ranged row is at its lower bound at the LP optimum:
#     no saved cut may remove a known integer-feasible point (test/cracpb1_points.txt.gz)
#     or have a MIP minimum below its right-hand side.
#  2. test/bm23_negL.mps.gz, which is test/bm23.mps.gz with each row a x <= b written as the ranged row -b <= -a x <= -lb + 3
#     (lb is a lower bound on a x from the variable bounds, so the upper end is redundant):
#     every ranged row is at its lower bound at the LP optimum, and the problem is the same as bm23,
#     so the cuts must be valid (MIP minimum >= rhs) and give the same bound and number of cuts as on bm23.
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
MIP_TIME=${MIP_TIME:-30} # time limit (seconds) for each MIP that minimizes a cut over the instance
TMP_DIR=$(mktemp -d)
trap 'rm -rf "$TMP_DIR"' EXIT

num_failed=0

# Run vpc; arguments: name instance d
run_vpc() {
  local name=$1 instance=$2 d=$3
  if ! "$VPC_EXE" -f "$instance" -d $d --rounds=1 --bb_runs=0 --save_cuts="${TMP_DIR}/${name}_d${d}.txt.gz" \
      --logfile="${TMP_DIR}/log.csv" "${VPC_ARGS[@]}" > "${TMP_DIR}/${name}_d${d}.out" 2>&1; then
    echo "$name d=$d: vpc failed (see output below)"
    tail -20 "${TMP_DIR}/${name}_d${d}.out"
    num_failed=$((num_failed + 1))
    return 1
  fi
  return 0
}

# Bound after adding the VPCs, as printed by vpc ("VPCs:" line of the results, or the summary line if there are no cuts)
vpc_bound() {
  local bound
  bound=$(grep -m1 '^VPCs:' "$1" | awk '{print $2}')
  if [ -z "$bound" ]; then
    bound=$(grep -o 'Final VPC obj value: [-+0-9.eE]*' "$1" | head -1 | sed 's/Final VPC obj value: //; s/\.$//')
  fi
  echo "$bound"
}
num_cuts() {
  zcat "$1" | grep -c '^CUT'
}

VPC_ARGS=("$@")

# 1. cracpb1
CRACPB1=${VPC_DIR}/data/instances/original/miplib2/cracpb1.mps.gz
for d in 2 8 16 32 64; do
  run_vpc cracpb1 "$CRACPB1" $d || continue
  echo -n "cracpb1 d=$d: "
  "$CHECKER" "$CRACPB1" "${TMP_DIR}/cracpb1_d${d}.txt.gz" "${VPC_DIR}/test/cracpb1_points.txt.gz" $MIP_TIME || num_failed=$((num_failed + 1))
done

# 2. bm23 with its rows written as ranged rows at their lower bound
BM23=${VPC_DIR}/test/bm23.mps.gz
BM23_NEGL=${VPC_DIR}/test/bm23_negL.mps.gz
for d in 2 8 32; do
  run_vpc bm23 "$BM23" $d || continue
  run_vpc bm23_negL "$BM23_NEGL" $d || continue
  echo -n "bm23_negL d=$d: "
  "$CHECKER" "$BM23_NEGL" "${TMP_DIR}/bm23_negL_d${d}.txt.gz" - $MIP_TIME || num_failed=$((num_failed + 1))
  bound=$(vpc_bound "${TMP_DIR}/bm23_d${d}.out")
  bound_negL=$(vpc_bound "${TMP_DIR}/bm23_negL_d${d}.out")
  cuts=$(num_cuts "${TMP_DIR}/bm23_d${d}.txt.gz")
  cuts_negL=$(num_cuts "${TMP_DIR}/bm23_negL_d${d}.txt.gz")
  if [ -z "$bound" ] || [ -z "$bound_negL" ] \
      || ! awk -v a="$bound" -v b="$bound_negL" 'BEGIN { d = a - b; if (d < 0) d = -d; s = (a < 0 ? -a : a); exit !(d <= 1e-6 * (s > 1 ? s : 1)) }' \
      || [ "$cuts" != "$cuts_negL" ]; then
    echo "FAIL: bm23_negL d=$d: bound $bound_negL with $cuts_negL cuts, but bm23 gives bound $bound with $cuts cuts"
    num_failed=$((num_failed + 1))
  else
    echo "bm23_negL d=$d: same bound as bm23 ($bound) with the same number of cuts ($cuts)"
  fi
done

if [ $num_failed -gt 0 ]; then
  echo "Cut validity test FAILED for $num_failed check(s)."
  exit 1
fi
echo "Cut validity test passed."
