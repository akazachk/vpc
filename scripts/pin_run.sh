#!/usr/bin/env bash
# Helper for run_experiments.sh: pin_run.sh <slot> <command>
# Runs <command> with bash, pinned with taskset to the <slot>-th CPU of $PIN (comma-separated),
# or unpinned if $PIN is empty. Children (vpc, Gurobi) inherit the CPU affinity.
slot=$1
shift
if [ -n "$PIN" ]; then
  IFS=, read -r -a C <<< "$PIN"
  cpu=${C[$((slot-1))]}
  exec taskset -c "$cpu" bash -c "$1"
else
  exec bash -c "$1"
fi
