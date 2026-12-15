#!/usr/bin/env bash
# Log the clock, temperature and thermal throttle counters of a list of CPUs until killed (issue #177).
#
# Usage: machine_clock_log.sh <out_csv> <cpu_list> [interval_s]
#   <cpu_list> comma-separated, e.g., 0,2,4,6,8,10,12,14; interval default 1 s.
# Appends one line per CPU per interval to <out_csv> (header written if the file is new or empty):
#   epoch,cpu,khz,core_temp_mC,pkg_temp_mC,core_throttle_count,pkg_throttle_count,pkg_energy_uj
#   khz                 /sys/devices/system/cpu/cpuN/cpufreq/scaling_cur_freq
#   core_temp_mC        coretemp hwmon input labeled "Core <core_id>" (core_id from cpuN/topology/core_id)
#   pkg_temp_mC         coretemp hwmon input labeled "Package id <physical_package_id>"
#   core/pkg_throttle   /sys/devices/system/cpu/cpuN/thermal_throttle/{core,package}_throttle_count
#   pkg_energy_uj       package energy counter, /sys/class/powercap/intel-rapl:0/energy_uj (RAPL); the
#                       same value on every CPU's line of a sample. Many kernels let only root read it,
#                       so it is empty otherwise. Watts = energy difference / time difference (it wraps
#                       around at max_energy_range_uj).
# A value that the machine does not expose is left empty. Reads sysfs only; changes nothing.
# Run it pinned to a CPU that no job uses (gurobi_presolve_solve.sh runs it with taskset on the clock CPU).
# SYSFS (default /sys) can point at another tree, for tests.

OUT=$1
CPUS=$2
INTERVAL=${3:-1}
if [ -z "$OUT" ] || [ -z "$CPUS" ]; then
  echo "Usage: machine_clock_log.sh <out_csv> <cpu_list> [interval_s]" >&2
  exit 2
fi
SYS=${SYSFS:-/sys}
LC_ALL=C

# The coretemp hwmon folder, if any
CT=""
for h in "$SYS"/class/hwmon/hwmon*; do
  if [ "$(cat "$h/name" 2> /dev/null)" = coretemp ]; then CT=$h; break; fi
done
# Input file of the coretemp sensor with this label, or ""
temp_input() {
  local f
  [ -n "$CT" ] || return
  for f in "$CT"/temp*_label; do
    if [ "$(cat "$f" 2> /dev/null)" = "$1" ]; then echo "${f%_label}_input"; return; fi
  done
}

RAPL="$SYS/class/powercap/intel-rapl:0/energy_uj"
if ! read -r V 2> /dev/null < "$RAPL"; then
  echo "machine_clock_log.sh: cannot read ${RAPL} (often root-only); no package energy" >&2
  RAPL=""
fi

IFS=, read -r -a C <<< "$CPUS"
declare -a FREQ CTEMP PTEMP CTHR PTHR
for i in "${!C[@]}"; do
  c=${C[$i]}
  d="$SYS/devices/system/cpu/cpu$c"
  FREQ[$i]="$d/cpufreq/scaling_cur_freq"
  CTEMP[$i]=$(temp_input "Core $(cat "$d/topology/core_id" 2> /dev/null)")
  PTEMP[$i]=$(temp_input "Package id $(cat "$d/topology/physical_package_id" 2> /dev/null)")
  CTHR[$i]="$d/thermal_throttle/core_throttle_count"
  PTHR[$i]="$d/thermal_throttle/package_throttle_count"
  echo "machine_clock_log.sh: cpu ${c}: core temp ${CTEMP[$i]:-none}, package temp ${PTEMP[$i]:-none}" >&2
done

# Reads file $1 into V (empty if missing)
rd() { V=""; [ -n "$1" ] && read -r V 2> /dev/null < "$1"; }

[ -s "$OUT" ] || echo "epoch,cpu,khz,core_temp_mC,pkg_temp_mC,core_throttle_count,pkg_throttle_count,pkg_energy_uj" > "$OUT"
SLEEP_PID=""
trap 'kill $SLEEP_PID 2> /dev/null; exit 0' TERM INT
while :; do
  t=${EPOCHREALTIME:-$(date +%s)}
  rd "$RAPL"; e=$V
  lines=""
  for i in "${!C[@]}"; do
    rd "${FREQ[$i]}"; k=$V
    rd "${CTEMP[$i]}"; ct=$V
    rd "${PTEMP[$i]}"; pt=$V
    rd "${CTHR[$i]}"; cth=$V
    rd "${PTHR[$i]}"; pth=$V
    lines+="$t,${C[$i]},$k,$ct,$pt,$cth,$pth,$e"$'\n'
  done
  printf '%s' "$lines" >> "$OUT"
  sleep "$INTERVAL" & SLEEP_PID=$!; wait $SLEEP_PID; SLEEP_PID=""
done
