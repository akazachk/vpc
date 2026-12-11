#!/usr/bin/env bash
# Run a job's command and log the clock speed of the CPU the job is pinned to (issue #153).
#
# Usage (prepare_rerun.sh writes this into each job's command):
#   clock_log.sh <samples_csv> <command> [args...]
#
# Runs <command> and, while it runs, samples the clock of the CPU this job is pinned to (run_rerun.sh pins
# each job to one CPU with taskset): one second after the start, then every CLOCK_INTERVAL seconds
# (default 1, since the same core can switch between fast and slow, and many B&B runs take 10-30 s).
# Each sample is the kernel's current frequency of that CPU, from
# /sys/devices/system/cpu/cpuN/cpufreq/scaling_cur_freq (kHz), or from "cpu MHz" in /proc/cpuinfo where
# cpufreq is missing. Samples go to <samples_csv> (epoch,cpu,khz), and a one-line summary to
# <samples_csv minus .csv>_summary.csv (cpu, samples, min/mean/max MHz, first/last sample time, source,
# sampler CPU, interval). No sample is taken while the core is idle before or after the command.
# vpc prints the wall-clock start and end of each Gurobi B&B run to log.out ("B&B run wall clock start: ...");
# analyze_rerun.py matches the samples to each run with those.
#
# The sampler runs on CPU CLOCK_CPU (run_rerun.sh -s sets it to a CPU that no job uses and that is not a
# hyperthread sibling of a job's CPU), so it does not take time on the measured core. Without CLOCK_CPU, it
# uses the highest-numbered online CPU that is neither this job's CPU nor its sibling.
# Nothing is logged if the job is not pinned to a single CPU (run_rerun.sh -c none), or if CLOCK_INTERVAL=0.
# The command's exit status is returned unchanged.

OUT=$1
shift
if [ -z "$OUT" ] || [ $# -eq 0 ]; then
  echo "Usage: clock_log.sh <samples_csv> <command> [args...]" >&2
  exit 2
fi
INTERVAL=${CLOCK_INTERVAL:-1}
if ! [[ $INTERVAL =~ ^[0-9]*\.?[0-9]+$ ]]; then
  echo "clock_log.sh: CLOCK_INTERVAL=${INTERVAL} is not a number of seconds; no clock log" >&2
  exec "$@"
fi
if awk -v x="$INTERVAL" 'BEGIN { exit !(x + 0 == 0) }'; then
  exec "$@"
fi
SUMMARY="${OUT%.csv}_summary.csv"

# Expand a CPU list such as 0-3,8,10-11
expand_list() {
  local IFS=, r
  for r in $1; do
    if [[ $r == *-* ]]; then seq "${r%-*}" "${r#*-}"; else echo "$r"; fi
  done
}

# The CPU this job is pinned to
ALLOWED=$(awk '/^Cpus_allowed_list:/ {print $2}' /proc/$$/status)
if ! [[ $ALLOWED =~ ^[0-9]+$ ]]; then
  echo "clock_log.sh: job not pinned to one CPU (allowed: ${ALLOWED}); no clock log" >&2
  exec "$@"
fi
CPU=$ALLOWED
SIBLINGS=$(expand_list "$(cat /sys/devices/system/cpu/cpu${CPU}/topology/thread_siblings_list 2>/dev/null || echo ${CPU})")

# The sampler's CPU: CLOCK_CPU if it is usable, else the highest online CPU outside this core
SCPU=""
if [ -n "$CLOCK_CPU" ]; then
  if ! [[ $CLOCK_CPU =~ ^[0-9]+$ ]] || [ ! -d /sys/devices/system/cpu/cpu${CLOCK_CPU} ]; then
    echo "clock_log.sh: CLOCK_CPU=${CLOCK_CPU} is not a CPU of this machine; choosing another" >&2
  elif echo "$SIBLINGS" | grep -qx "$CLOCK_CPU"; then
    echo "clock_log.sh: CLOCK_CPU=${CLOCK_CPU} is this job's core (CPU ${CPU}, siblings $(echo $SIBLINGS)); choosing another" >&2
  else
    SCPU=$CLOCK_CPU
  fi
fi
if [ -z "$SCPU" ]; then
  for c in $(expand_list "$(cat /sys/devices/system/cpu/online)" | sort -rn); do
    if ! echo "$SIBLINGS" | grep -qx "$c"; then
      SCPU=$c
      break
    fi
  done
fi
if [ -z "$SCPU" ]; then
  echo "clock_log.sh: no CPU outside this job's core for the sampler; no clock log" >&2
  exec "$@"
fi

FREQ_FILE=/sys/devices/system/cpu/cpu${CPU}/cpufreq/scaling_cur_freq
if [ -r "$FREQ_FILE" ]; then
  SRC=scaling_cur_freq
else
  SRC=proc_cpuinfo
fi
# Sets KHZ to the current frequency (kHz) of the job's CPU, or to "" if it cannot be read
read_khz() {
  KHZ=""
  if [ "$SRC" == "scaling_cur_freq" ]; then
    read -r KHZ < "$FREQ_FILE" 2>/dev/null
  else
    KHZ=$(awk -v c="$CPU" -F': *' '$1 ~ /^processor/ {p = $2} p == c && $1 ~ /^cpu MHz/ {printf "%d", $2 * 1000; exit}' /proc/cpuinfo)
  fi
}

if ! echo "epoch,cpu,khz" 2> /dev/null > "$OUT"; then
  echo "clock_log.sh: cannot write ${OUT}; no clock log" >&2
  exec "$@"
fi
rm -f "$SUMMARY"
echo "clock_log.sh: logging the clock of CPU ${CPU} (${SRC}) every ${INTERVAL} s from CPU ${SCPU} to ${OUT}" >&2

# Like the nohup it wraps, this script ignores a hangup (set before the command starts, so the command and
# the sampler inherit it); TERM and INT are passed on to the command below
trap '' HUP
"$@" &
CMD_PID=$!

(
  LC_ALL=C # a decimal point in EPOCHREALTIME, whatever the locale (this subshell only)
  # Move this sampler off the job's core before doing anything else; give up rather than sample from it
  if ! taskset -pc "$SCPU" $BASHPID > /dev/null 2>&1; then
    echo "clock_log.sh: could not move the sampler to CPU ${SCPU}; no clock log" >&2
    exit 0
  fi
  # Sleep in the background so that a TERM from below ends the sampler at once, quietly
  SLEEP_PID=""
  trap 'kill $SLEEP_PID 2> /dev/null; exit 0' TERM
  sleep 1 & SLEEP_PID=$!; wait $SLEEP_PID; SLEEP_PID=""
  while kill -0 $CMD_PID 2> /dev/null; do
    read_khz
    printf '%s,%s,%s\n' "${EPOCHREALTIME:-$(date +%s)}" "$CPU" "$KHZ" >> "$OUT"
    sleep "$INTERVAL" & SLEEP_PID=$!; wait $SLEEP_PID; SLEEP_PID=""
  done
) &
SAMPLER_PID=$!

trap 'kill -s TERM $CMD_PID 2> /dev/null' TERM
trap 'kill -s INT $CMD_PID 2> /dev/null' INT
wait $CMD_PID
STATUS=$?
# wait returns early (status > 128) when a trapped signal arrives; wait for the command itself to end
while [ $STATUS -ne 127 ] && kill -0 $CMD_PID 2> /dev/null; do
  wait $CMD_PID
  STATUS=$?
done
# If the command ended just as a signal interrupted wait, bash still holds its exit status: take it
wait $CMD_PID 2> /dev/null
LAST=$?
if [ $LAST -ne 127 ]; then
  STATUS=$LAST
fi
kill -TERM $SAMPLER_PID 2> /dev/null
wait $SAMPLER_PID 2> /dev/null

awk -F, -v src="$SRC" -v scpu="$SCPU" -v iv="$INTERVAL" -v cpu="$CPU" '
  NR > 1 && $3 != "" { n++; s += $3; if (n == 1 || $3 < mn) mn = $3; if ($3 > mx) mx = $3; if (t0 == "") t0 = $1; t1 = $1 }
  END {
    print "cpu,samples,min_mhz,mean_mhz,max_mhz,first_epoch,last_epoch,source,sampler_cpu,interval_s"
    if (n > 0) printf "%s,%d,%.0f,%.0f,%.0f,%s,%s,%s,%s,%s\n", cpu, n, mn / 1000, s / n / 1000, mx / 1000, t0, t1, src, scpu, iv
    else printf "%s,0,,,,,,%s,%s,%s\n", cpu, src, scpu, iv
  }' "$OUT" > "$SUMMARY"
exit $STATUS
