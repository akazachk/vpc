#!/usr/bin/env python3
"""
Pre-registered analysis of the rerun of 28 (instance, disj_terms) pairs.
See scripts/rerun28/README.md for the plan; this script implements it as written there.

Usage:
  python3 analyze_rerun.py RESULTS_DIR [--pairs pairs.csv] [--out rerun28_results.csv]
  python3 analyze_rerun.py SOLGIVEN_RESULTS_DIR --setup solgiven --primary PRIMARY_RESULTS_DIR
      [--out rerun28-solgiven_results.csv]
  Either form also takes [--cpufreq MACHINE_CLOCK_CSV --joblog JOB_LIST.joblog] (see "Clock" below).

RESULTS_DIR is searched recursively for vpc-rerun28.csv files (one per job, written by the
commands from prepare_rerun.sh). Each file has the two header rows that the vpc code writes.

Primary test, per pair, on the paired per-seed differences
  delta_i = log(no-cut B&B time_i) - log(VPC B&B time_i),  i = 1..20 seeds
  faster set: one-sided Wilcoxon signed-rank, H1: VPC B&B time is smaller (delta > 0)
  slower set: one-sided Wilcoxon signed-rank, H1: VPC B&B time is larger  (delta < 0)
  Holm correction within each set (13 faster pairs, 15 slower pairs), alpha = 0.05.
Censoring: a run that reaches its B&B time limit is recorded at the limit (see README).
A pair with no VPCs generated, or with no usable seeds, counts as not confirmed (p = 1).
Secondary (reported, not part of the confirmation): the same test with VPC generation time
added to every VPC run, with its own Holm correction.

--setup solgiven analyzes the second setup (README, "Second setup: optimal solution given"): the same pairs,
seeds and cuts, with --bb_strategy=8728 (the optimal solution given to Gurobi as a MIP start, and BestBdStop at
the stored optimum). It runs the same test, labeled secondary: it was added after the plan was registered and
confirms nothing. Its jobs load the primary jobs' cuts, so their VPC_GEN_TIME is only the time to load them;
--primary takes the generation time (for the test with generation time added) and the number of cuts (which
must match) from the primary run. compare_setups.py puts the two results tables side by side.

Checks on each run (notes only; they do not change the test): runs that finished below the time limit with an
objective value that differs from IP OBJ by more than Gurobi's gap tolerance (1e-4, relative; for solgiven,
not counting runs with no solution); for solgiven, runs, finished or at the time limit, that ended with no
solution under the cutoff (CUTOFF_NO_SOL = 1, or an objective of 1e100 in results without that column: since
#136 a stored optimum better than the true optimum by more than 1e-9 * max(1, |IP OBJ|), or a start the cutoff
rejects, leaves the run with no solution; issue #151), runs that stopped with a solution and a gap above 1e-4
(unexpected with the cutoff), and runs whose last improving solution came after 1 s and 1% of the run and
whose final objective value beats IP OBJ by more than Gurobi's gap tolerance (1e-4, relative): the stored
optimum, and so the start, was not optimal. A late improvement smaller than that is treated as within Gurobi's
tolerances and is not counted (issues #147 and #157: Gurobi accepts solutions within its feasibility and
integrality tolerances, so a run can end a little below a correct optimum, by more than the 1e-9 the code uses
for Cutoff and BestBdStop, which stays as it is; the 1e-4 is a convention borrowed from MIPGap, not a bound
derived from those tolerances); so a run that did not use its start but still ended at the stored optimum is
not flagged either. The check assumes minimization, as in all 28 pairs.

Work units (information only; issue #154): a vpc built at or after #154 also writes Gurobi's work units of each
B&B run (ALL REF WORK, ALL REF+V WORK, at the end of the row). Work units do not depend on the clock speed or
on other load on the machine (for a given seed, thread count and Gurobi version), so they show how much of a
time difference is machine noise. Per pair: ref_work_gm and vpc_work_gm (geometric means), speedup_work
(geometric mean of no-cut work / VPC work over the seeds that have both) and p_work (the same one-sided
Wilcoxon test as for time, without the Holm correction), over the seeds where neither run reached the time
limit (at the limit, the work a run gets done depends on the machine's speed). The pre-registered test and its columns are unchanged, and results without these columns give the
same output as before.

Clock (information only; issue #153): the clock speed of the job's CPU while it ran, as clock_cpu,
clock_samples and clock_min/mean/max_mhz. It comes from the job folder's cpufreq.csv (written by clock_log.sh,
every second), or, for a job without one, from a machine-wide file given with --cpufreq (a header
epoch,cpuN,cpuM,... and one row per sample, in kHz, as the one-line sampler in the README writes), cut to the
job's start and end from the GNU parallel job log (--joblog) on the CPU that the job's results row names
(cpu_id). Each sample is the kernel's current frequency at that moment, not an average over the interval.
When log.out has vpc's "B&B run wall clock start/end" lines (a vpc built at or after #153), the job's
samples are also split by B&B run (seed i runs no cuts, then VPCs): clock_ref_mhz and clock_vpc_mhz are each
arm's mean over its runs, clock_seeds_vpc_slower / clock_seeds_ref_slower count seeds where that arm's mean
was more than 2% below the other's, the notes say when the arm means differ by more than 2%, and
<out>_clock_runs.csv has one row per run. None of this changes the tests.
"""
import argparse
import csv
import glob
import os
import sys

import numpy as np
import pandas as pd
import scipy
from scipy.stats import wilcoxon

ALPHA = 0.05
SEED = 7919
NUM_RUNS = 20
BB_MODE = 11
BB_STRATEGY = {'primary': 536, 'solgiven': 8728}  # 8728 = 536 + use_best_bound (8192)
GUROBI_MAJOR = '14'  # the rerun uses Gurobi 14 (the screen used 10.0.3); see README, "Gurobi version"
TIMEOUT_TOL = 1e-3  # relative: a time >= (1 - tol) * limit counts as reaching the limit
GAP_TOL = 1e-4  # Gurobi's default MIPGap (relative), which the code does not change
NO_SOL_OBJ = 1e99  # the code writes GRB_INFINITY (1e100) as the objective of a run with no solution
CLOCK_DIFF = 0.02  # relative: a difference in mean clock between the arms that the notes mention (issue #153)
RUN_START = 'B&B run wall clock start:'  # printed by vpc (GurobiHelper.cpp) around each Gurobi B&B run
RUN_END = 'B&B run wall clock end:'
LABEL = {'primary': 'PRIMARY (pre-registered)',
    'solgiven': 'SECONDARY: optimal solution given (not pre-registered; confirms nothing)'}


def parse_times(s):
  """Parse a ';'-separated list of times, as written in the ALL ... columns."""
  if s is None or (isinstance(s, float) and np.isnan(s)):
    return None
  vals = [v for v in str(s).split(';') if v.strip() != '']
  try:
    return np.array([float(v) for v in vals])
  except ValueError:
    return None


def parse_work(s, n):
  """The first n values of a ';'-separated list of work units (a blank entry is a run without them, as nan),
  or None if the column is missing or blank."""
  if s is None or (isinstance(s, float) and np.isnan(s)) or str(s).strip() == '':
    return None
  try:
    vals = [float(v) if v.strip() != '' else np.nan for v in str(s).split(';')][:n]
  except ValueError:
    return None
  return np.array(vals + [np.nan] * (n - len(vals)))


def cuts_not_added(r):
  """
  Columns of a results row named ... NUM_CUTS_NOT_ADDED that are non-zero (cuts that the Gurobi user cut
  callback could not add as user cuts), as {column: largest value}. The ALL ... columns hold one value per
  B&B run, separated by ';'. Logs from builds without these columns give {}.
  """
  found = {}
  for col in r.index:
    if 'NUM_CUTS_NOT_ADDED' not in str(col):
      continue
    vals = parse_times(r[col])
    if vals is not None and len(vals) > 0 and np.nanmax(vals) > 0:
      found[col] = int(np.nanmax(vals))
  return found


def wilcoxon_one_sided(delta, alternative):
  """
  One-sided Wilcoxon signed-rank test on delta (zeros dropped, zero_method='wilcox').
  Exact null distribution when there are no zeros and no ties in |delta|;
  otherwise the normal approximation with continuity correction.
  Returns (p, n_used, method).
  """
  delta = np.asarray(delta, dtype=float)
  nz = delta[delta != 0]
  if len(nz) == 0:
    return 1.0, 0, 'all-zero'
  has_ties = len(np.unique(np.abs(nz))) < len(nz)
  has_zeros = len(nz) < len(delta)
  if not has_ties and not has_zeros:
    res = wilcoxon(nz, alternative=alternative, zero_method='wilcox', method='exact')
    return float(res.pvalue), len(nz), 'exact'
  res = wilcoxon(delta, alternative=alternative, zero_method='wilcox', correction=True, method='approx')
  return float(res.pvalue), len(nz), 'approx'


def holm(pvals):
  """Holm step-down adjusted p-values."""
  p = np.asarray(pvals, dtype=float)
  m = len(p)
  order = np.argsort(p, kind='mergesort')
  adj = np.empty(m)
  running = 0.
  for rank, idx in enumerate(order):
    running = max(running, (m - rank) * p[idx])
    adj[idx] = min(1., running)
  return adj


def run_checks(r, setup, ok, lim):
  """
  Per-run checks, as notes. ok: runs that finished below the time limit, per arm ('REF', 'REF+V').
  Returns (notes, counts).
  """
  notes, counts = '', {}
  ip = pd.to_numeric(r.get('IP OBJ'), errors='coerce')
  for arm, name in [('REF', 'no-cut'), ('REF+V', 'VPC')]:
    obj = parse_times(r.get(f'ALL {arm} OBJ'))
    bnd = parse_times(r.get(f'ALL {arm} BOUND'))
    tim = parse_times(r.get(f'ALL {arm} TIME'))
    last = parse_times(r.get(f'ALL {arm} LAST_SOL_TIME'))
    fin = ok[arm]
    if obj is None or len(obj) < len(fin):
      continue
    obj = obj[:len(fin)]
    # solgiven: runs that ended with no solution under the cutoff (CUTOFF_NO_SOL = 1; issue #151); the code
    # writes their objective as 1e100 and their bound as the cutoff. Results without that column: objective 1e100.
    nosol = np.zeros(len(fin), dtype=bool)
    if setup == 'solgiven':
      cns = parse_times(r.get(f'ALL {arm} CUTOFF_NO_SOL'))
      if cns is not None and len(cns) >= len(fin):
        nosol = cns[:len(fin)] > 0
      else:
        nosol = obj >= NO_SOL_OBJ
    if np.isfinite(ip):
      off = fin & ~nosol & np.isfinite(obj) & (np.abs(obj - ip) > GAP_TOL * max(abs(ip), 1e-10))
      if off.any():
        notes += f'{name}: {int(off.sum())} finished runs end at an objective value other than IP OBJ; '
    if setup != 'solgiven':
      continue
    counts[f'{name}_no_solution'] = int(nosol.sum())
    if nosol.any():
      notes += (f'{name}: {int(nosol.sum())} runs ended with no solution under the cutoff (stored optimum better '
          'than the true optimum, or start rejected and no solution found); their times are not proofs of optimality; ')
    if bnd is not None and len(bnd) >= len(fin):
      bnd = bnd[:len(fin)]
      gap = np.abs(obj - bnd) / np.maximum(np.abs(obj), 1e-10)  # Gurobi's relative gap
      early = fin & ~nosol & np.isfinite(obj) & np.isfinite(bnd) & (gap > GAP_TOL)
      counts[f'{name}_early_stops'] = int(early.sum())
      if early.any():
        notes += (f'{name}: {int(early.sum())} runs stopped with a solution and gap above 1e-4 (unexpected: the cutoff '
            'and bound stop at the stored optimum +/- 1e-9 relative leave a gap of about 2e-9; see log.out); ')
    if last is not None and tim is not None and len(last) >= len(fin) and len(tim) >= len(fin):
      # A late improvement counts only if the run ends below the stored optimum by more than Gurobi's gap tolerance
      # (minimization, as in all 28 pairs); smaller ones are treated as within Gurobi's feasibility and integrality
      # tolerances (issues #147, #157). The 1e-9 tolerance for Cutoff and BestBdStop is not used here.
      if np.isfinite(ip):
        beats = np.isfinite(obj) & (obj < ip - GAP_TOL * max(abs(ip), 1e-10))
      else:
        beats = np.ones(len(fin), dtype=bool)  # no stored optimum to compare with: count every late improvement
      late = (last[:len(fin)] > np.maximum(1., 0.01 * tim[:len(fin)])) & beats
      counts[f'{name}_late_solutions'] = int(late.sum())
      if late.any() and np.isfinite(ip):
        notes += f'{name}: {int(late.sum())} runs found a solution better than IP OBJ after the start (stored optimum not optimal?); '
      elif late.any():
        notes += f'{name}: {int(late.sum())} runs improved their solution after the start (no IP OBJ to compare with); '
  return notes, counts


def read_results(results_dir):
  files = sorted(glob.glob(os.path.join(results_dir, '**', 'vpc-rerun28.csv'), recursive=True))
  if not files:
    sys.exit(f'No vpc-rerun28.csv files found under {results_dir}')
  frames = []
  for f in files:
    try:
      df = pd.read_csv(f, header=1, low_memory=False)
    except Exception as e:  # empty or truncated file from a job that crashed
      print(f'*** WARNING: could not read {f}: {e}', file=sys.stderr)
      continue
    df = df.copy()
    df['_file'] = f
    frames.append(df)
  return pd.concat(frames, ignore_index=True).copy()


def read_job_clock(job_dir):
  """Samples (kHz) and CPU from the job folder's cpufreq.csv (clock_log.sh), or None if there is none."""
  f = os.path.join(job_dir, 'cpufreq.csv')
  if not os.path.isfile(f):
    return None
  try:
    df = pd.read_csv(f)
  except Exception:  # empty file from a job that was cut off at once
    return None
  epoch = pd.to_numeric(df.get('epoch'), errors='coerce')
  khz = pd.to_numeric(df.get('khz'), errors='coerce')
  ok = epoch.notna() & khz.notna()
  cpus = pd.to_numeric(df.get('cpu'), errors='coerce').dropna().unique()
  return dict(cpu=int(cpus[0]) if len(cpus) == 1 else np.nan, epoch=epoch[ok].values, khz=khz[ok].values,
      source='job')


def read_joblog(path):
  """GNU parallel job log: job folder (parent/name, as in the command) -> (start epoch, end epoch)."""
  jl = pd.read_csv(path, sep='\t', quoting=csv.QUOTE_NONE)
  spans = {}
  for row in jl.itertuples():
    for tok in str(row.Command).split():
      if tok.startswith('--logfile='):
        folder = os.path.dirname(tok[len('--logfile='):])
        key = os.path.join(os.path.basename(os.path.dirname(folder)), os.path.basename(folder))
        start, end = float(row.Starttime), float(row.Starttime) + float(row.JobRuntime)
        if key not in spans or start > spans[key][0]:  # a resumed job: keep the latest attempt
          spans[key] = (start, end)
  return spans


def machine_clock(machine, spans, job_dir, cpu):
  """Samples (kHz) of CPU cpu in the machine-wide file during the job's run, or None."""
  key = os.path.join(os.path.basename(os.path.dirname(job_dir)), os.path.basename(job_dir))
  col = f'cpu{cpu}'
  if key not in spans or col not in machine:
    return None
  start, end = spans[key]
  m = machine[(machine['epoch'] >= start) & (machine['epoch'] <= end)]
  khz = pd.to_numeric(m[col], errors='coerce')
  ok = khz.notna()
  return dict(cpu=cpu, epoch=m['epoch'][ok].values, khz=khz[ok].values, source='machine file')


def run_spans(log_text):
  """(start, end) wall-clock times of the Gurobi B&B runs that vpc printed to log.out, in order.
  A start with no end (a run cut off, e.g. before a resumed job started again) is dropped."""
  spans, pending = [], None
  for line in log_text.splitlines():
    line = line.strip()
    try:
      if line.startswith(RUN_START):
        pending = float(line[len(RUN_START):])
      elif line.startswith(RUN_END) and pending is not None:
        spans.append((pending, float(line[len(RUN_END):])))
        pending = None
    except ValueError:
      pending = None
  return spans


def run_clock(clk, spans, arms, n, pair):
  """Clock samples of each B&B run: vpc runs the arms in turn on each seed (no cuts, then VPCs).
  Returns per-run rows and per-pair columns, or (None, None) if the runs cannot be matched."""
  if n <= 0 or len(spans) < len(arms) * n:
    return None, None
  spans = spans[-len(arms) * n:]  # a resumed job's log.out also holds the earlier attempt's runs
  epoch, khz = clk['epoch'], clk['khz']
  runs = []
  for i, (t0, t1) in enumerate(spans):
    inside = khz[(epoch >= t0) & (epoch < t1)]
    runs.append(dict(pair, seed=i // len(arms) + 1, arm=arms[i % len(arms)], start=t0, end=t1,
        wall_time=t1 - t0, clock_samples=len(inside),
        clock_mean_mhz=inside.mean() / 1000 if len(inside) else np.nan,
        clock_min_mhz=inside.min() / 1000 if len(inside) else np.nan))
  R_ = pd.DataFrame(runs)
  cols = dict(clock_runs_sampled=int((R_.clock_samples > 0).sum()))
  name = {'REF': 'ref', 'REF+V': 'vpc'}
  for arm in arms:
    sub = R_[R_.arm == arm]
    inside = np.concatenate([khz[(epoch >= t0) & (epoch < t1)] for t0, t1 in zip(sub.start, sub.end)])
    cols[f'clock_{name[arm]}_mhz'] = inside.mean() / 1000 if len(inside) else np.nan
    cols[f'clock_{name[arm]}_min_mhz'] = inside.min() / 1000 if len(inside) else np.nan
  if len(arms) == 2:
    w = R_.pivot(index='seed', columns='arm', values='clock_mean_mhz').dropna()
    cols['clock_seeds_vpc_slower'] = int((w['REF+V'] < (1 - CLOCK_DIFF) * w['REF']).sum())
    cols['clock_seeds_ref_slower'] = int((w['REF'] < (1 - CLOCK_DIFF) * w['REF+V']).sum())
  return runs, cols


def main():
  here = os.path.dirname(os.path.abspath(__file__))
  ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
  ap.add_argument('results_dir')
  ap.add_argument('--pairs', default=os.path.join(here, 'pairs.csv'))
  ap.add_argument('--setup', choices=['primary', 'solgiven'], default='primary')
  ap.add_argument('--primary', default=None,
      help='solgiven only: the primary run\'s results folder (for generation times and cut counts)')
  ap.add_argument('--out', default=None,
      help='default: rerun28_results.csv, or rerun28-solgiven_results.csv with --setup solgiven')
  ap.add_argument('--cpufreq', default=None,
      help='machine-wide clock samples (header epoch,cpuN,...; kHz), for jobs without cpufreq.csv; needs --joblog')
  ap.add_argument('--joblog', default=None, help='the GNU parallel job log of the run (<job_list>.joblog)')
  args = ap.parse_args()
  if (args.cpufreq is None) != (args.joblog is None):
    sys.exit('--cpufreq and --joblog go together')
  if args.out is None:
    args.out = 'rerun28_results.csv' if args.setup == 'primary' else 'rerun28-solgiven_results.csv'
  if args.primary and args.setup != 'solgiven':
    sys.exit('--primary is for --setup solgiven only')

  pairs = pd.read_csv(args.pairs)
  res = read_results(args.results_dir)
  res['inst'] = res['INSTANCE'].astype(str).str.replace('_presolved', '', regex=False)
  print(f'=== {LABEL[args.setup]}')
  print(f'scipy {scipy.__version__}; read {res["_file"].nunique()} result files')
  prim = None
  if args.setup == 'solgiven':
    if args.primary:
      prim = read_results(args.primary)
      prim['inst'] = prim['INSTANCE'].astype(str).str.replace('_presolved', '', regex=False)
    else:
      print('*** WARNING: no --primary; the test with generation time added is skipped (p_incl_gen = 1)')

  machine, spans = None, {}
  if args.cpufreq:
    machine = pd.read_csv(args.cpufreq)
    machine['epoch'] = pd.to_numeric(machine['epoch'], errors='coerce')
    spans = read_joblog(args.joblog)

  rows = []
  clock_runs = []
  for pr in pairs.itertuples():
    alt = 'greater' if pr.set == 'faster' else 'less'
    rec = dict(set=pr.set, group=pr.group, instance=pr.instance, d=pr.disj_terms,
        bb_timelimit=pr.bb_timelimit, screen_speedup=pr.screen_speedup, notes='')
    sub = res[(res.inst == pr.instance) & (res.disj_terms == pr.disj_terms)]
    if len(sub) == 0:
      rec.update(p=1.0, n=0, status='missing')
      rows.append(rec)
      continue
    if len(sub) > 1:
      rec['notes'] += f'{len(sub)} rows, using the last; '
    r = sub.iloc[-1]

    # Check that the run used the pre-registered settings
    checks = {'random_seed': SEED, 'bb_runs': NUM_RUNS, 'bb_mode': BB_MODE,
        'bb_strategy': BB_STRATEGY[args.setup], 'bb_timelimit': float(pr.bb_timelimit)}
    for col, want in checks.items():
      if col in r.index and float(r[col]) != float(want):
        rec['notes'] += f'{col}={r[col]} (expected {want}); '
    # Warnings that the Gurobi code writes to the job's log.out (see README, "Code version")
    log_out = os.path.join(os.path.dirname(r['_file']), 'log.out')
    log_text = ''
    if os.path.isfile(log_out):
      with open(log_out, errors='replace') as fh:
        log_text = fh.read()
      k = log_text.count('user cuts were not added')
      if k > 0:
        rec['notes'] += f'cuts not added in {k} VPC runs; '
      k = log_text.count('cuts could not be added')
      if k > 0:
        rec['notes'] += f'"cuts could not be added" warning in {k} runs; '
      k = log_text.count('lazy copies could not be added')
      if k > 0:
        rec['notes'] += f'"lazy copies could not be added" warning in {k} runs; '
      k = log_text.count('No feasible solution found before stopping')
      if k > 0:
        rec['notes'] += f'{k} runs stopped with no solution; '
    else:
      rec['notes'] += 'no log.out; '
    # Clock of the job's CPU (information only)
    job_dir = os.path.dirname(r['_file'])
    row_cpu = pd.to_numeric(r.get('cpu_id', np.nan), errors='coerce')
    clk = read_job_clock(job_dir)
    if clk is None and machine is not None and np.isfinite(row_cpu):
      clk = machine_clock(machine, spans, job_dir, int(row_cpu))
    if clk is not None and len(clk['khz']) == 0:
      rec['notes'] += 'no clock samples; '
    if clk is not None:
      khz = clk['khz']
      rec.update(clock_cpu=clk['cpu'], clock_samples=len(khz), clock_source=clk['source'],
          clock_min_mhz=khz.min() / 1000 if len(khz) else np.nan,
          clock_mean_mhz=khz.mean() / 1000 if len(khz) else np.nan,
          clock_max_mhz=khz.max() / 1000 if len(khz) else np.nan)
      if np.isfinite(row_cpu) and row_cpu >= 0 and np.isfinite(clk['cpu']) and int(row_cpu) != int(clk['cpu']):
        rec['notes'] += f"clock log is for CPU {clk['cpu']}, but the run reports CPU {int(row_cpu)}; "
    not_added = cuts_not_added(r)
    if not_added:
      rec['notes'] += 'NUM_CUTS_NOT_ADDED > 0 (' + ', '.join(f'{c}: {v}' for c, v in not_added.items()) + '); '
    rec['gurobi_version'] = r.get('gurobi_version', '')
    if not str(rec['gurobi_version']).startswith(GUROBI_MAJOR + '.'):
      rec['notes'] += f"Gurobi {rec['gurobi_version']} (expected {GUROBI_MAJOR}.x); "
    rec['vpc_version'] = r.get('vpc_version', '')

    num_vpc = pd.to_numeric(r.get('NUM VPC', 0), errors='coerce')
    if not np.isfinite(num_vpc):
      # partial row: the job wrote its parameters but was cut off before writing its results
      rec.update(p=1.0, n=0, status='incomplete row')
      rows.append(rec)
      continue
    gen = float(r.get('VPC_GEN_TIME', np.nan))
    if args.setup == 'solgiven':
      gen = np.nan  # VPC_GEN_TIME here is only the time to load the primary job's cuts
      if prim is not None:
        psub = prim[(prim.inst == pr.instance) & (prim.disj_terms == pr.disj_terms)]
        if len(psub) == 0:
          rec['notes'] += 'no primary row; '
        else:
          pr_row = psub.iloc[-1]
          gen = float(pr_row.get('VPC_GEN_TIME', np.nan))
          p_num = pd.to_numeric(pr_row.get('NUM VPC', 0), errors='coerce')
          if not np.isfinite(p_num):
            rec['notes'] += 'primary row incomplete (no NUM VPC); '
          elif p_num != num_vpc:
            rec['notes'] += f'NUM VPC {int(num_vpc)} here, {int(p_num)} in the primary run (not the same cuts); '
    rec.update(num_vpc=int(num_vpc), screen_num_vpc=pr.screen_num_vpc, gen_time=gen, screen_gen_time=pr.screen_gen_time)
    a = parse_times(r.get('ALL REF TIME'))
    b = parse_times(r.get('ALL REF+V TIME'))
    if num_vpc <= 0 or a is None or b is None:
      # runBBTests skips both arms when no VPCs are generated
      rec.update(p=1.0, n=0, status='no cuts' if num_vpc <= 0 else 'no times')
      rows.append(rec)
      continue
    if clk is not None and len(clk['khz']) > 0 and len(a) == len(b):
      bb_spans = run_spans(log_text)
      runs, cols = run_clock(clk, bb_spans, ['REF', 'REF+V'], len(a),
          dict(set=pr.set, instance=pr.instance, d=pr.disj_terms)) if bb_spans else (None, None)
      if cols is None:
        if bb_spans:  # with no start/end lines at all (a vpc built before #153), the clock is per job only
          rec['notes'] += f'clock not matched to runs ({len(bb_spans)} run start/end times in log.out, {2 * len(a)} runs); '
      else:
        rec.update(cols)
        for run, t in zip(runs, np.ravel(np.column_stack([a, b]))):
          run['bb_time'] = t
        clock_runs.extend(runs)
        ref_c, vpc_c = cols['clock_ref_mhz'], cols['clock_vpc_mhz']
        if np.isfinite(ref_c) and np.isfinite(vpc_c) and abs(ref_c - vpc_c) > CLOCK_DIFF * max(ref_c, vpc_c):
          slower = 'VPC' if vpc_c < ref_c else 'no-cut'
          rec['notes'] += (f'{slower} runs ran at a {100 * abs(ref_c - vpc_c) / max(ref_c, vpc_c):.1f}% lower '
              f'mean clock ({ref_c:.0f} vs {vpc_c:.0f} MHz, no-cut vs VPC); ')
    n = min(len(a), len(b))
    if len(a) != NUM_RUNS or len(b) != NUM_RUNS:
      rec['notes'] += f'{len(a)} no-cut and {len(b)} VPC times; '
    a, b = a[:n], b[:n]

    # Censoring at the time limit
    lim = float(pr.bb_timelimit)
    a_to = a >= (1 - TIMEOUT_TOL) * lim
    b_to = b >= (1 - TIMEOUT_TOL) * lim
    a = np.where(a_to, lim, a)
    b = np.where(b_to, lim, b)
    a = np.maximum(a, 1e-3)  # guard log(0)
    b = np.maximum(b, 1e-3)

    delta = np.log(a) - np.log(b)
    p, n_used, method = wilcoxon_one_sided(delta, alt)
    delta_gen = np.log(a) - np.log(b + gen)
    p_gen, _, _ = wilcoxon_one_sided(delta_gen, alt) if np.isfinite(gen) else (1.0, 0, 'no gen time')

    chk_notes, chk_counts = run_checks(r, args.setup, {'REF': ~a_to, 'REF+V': ~b_to}, lim)
    rec['notes'] += chk_notes
    rec.update(chk_counts)

    rec.update(status='ok', n=n, n_nonzero=n_used, method=method, p=p, p_incl_gen=p_gen,
        speedup=float(np.exp(delta.mean())),
        speedup_incl_gen=float(np.exp(delta_gen.mean())) if np.isfinite(gen) else np.nan,
        vpc_wins=int((b < a).sum()), vpc_losses=int((b > a).sum()),
        ref_gm=float(np.exp(np.log(a).mean())), vpc_gm=float(np.exp(np.log(b).mean())),
        ref_timeouts=int(a_to.sum()), vpc_timeouts=int(b_to.sum()))

    # Gurobi work units (information only; issue #154)
    wa = parse_work(r.get('ALL REF WORK'), n)
    wb = parse_work(r.get('ALL REF+V WORK'), n)
    if wa is not None and wb is not None:
      both = np.isfinite(wa) & np.isfinite(wb) & (wa > 0) & (wb > 0)
      at_limit = both & (a_to | b_to)
      both &= ~(a_to | b_to)  # at the time limit, the work done depends on the machine's speed
      if at_limit.sum() > 0:
        rec['notes'] += f'work units leave out {int(at_limit.sum())} seeds with a run at the time limit; '
      if both.sum() > 0:
        dw = np.log(wa[both]) - np.log(wb[both])
        p_w, _, _ = wilcoxon_one_sided(dw, alt)
        rec.update(n_work=int(both.sum()), ref_work_gm=float(np.exp(np.log(wa[both]).mean())),
            vpc_work_gm=float(np.exp(np.log(wb[both]).mean())), speedup_work=float(np.exp(dw.mean())), p_work=p_w)
      if (both | at_limit).sum() < n:
        rec['notes'] += f'work units for {int((both | at_limit).sum())} of {n} seeds; '
    rows.append(rec)

  R = pd.DataFrame(rows)
  for col in ['p_incl_gen']:
    if col not in R:
      R[col] = np.nan
  R['p_incl_gen'] = R['p_incl_gen'].fillna(1.0)
  R['p_holm'] = np.nan
  R['p_holm_incl_gen'] = np.nan
  for s in ['faster', 'slower']:
    m = R.set == s
    R.loc[m, 'p_holm'] = holm(R.loc[m, 'p'].values)
    R.loc[m, 'p_holm_incl_gen'] = holm(R.loc[m, 'p_incl_gen'].values)
  R['confirmed'] = R['p_holm'] < ALPHA
  R['confirmed_incl_gen'] = R['p_holm_incl_gen'] < ALPHA

  R.to_csv(args.out, index=False)
  if clock_runs:
    runs_out = os.path.splitext(args.out)[0] + '_clock_runs.csv'
    pd.DataFrame(clock_runs).to_csv(runs_out, index=False)
  show = ['set', 'group', 'instance', 'd', 'status', 'n', 'speedup', 'speedup_incl_gen', 'vpc_wins',
      'ref_timeouts', 'vpc_timeouts', 'p', 'p_holm', 'confirmed', 'p_holm_incl_gen', 'confirmed_incl_gen',
      'num_vpc', 'screen_num_vpc', 'gen_time', 'screen_gen_time', 'screen_speedup',
      'no-cut_no_solution', 'VPC_no_solution', 'no-cut_early_stops', 'VPC_early_stops',
      'no-cut_late_solutions', 'VPC_late_solutions', 'speedup_work', 'p_work', 'clock_cpu', 'clock_samples',
      'clock_min_mhz', 'clock_mean_mhz', 'clock_max_mhz', 'clock_ref_mhz', 'clock_vpc_mhz',
      'clock_seeds_vpc_slower', 'clock_seeds_ref_slower', 'notes']
  show = [c for c in show if c in R]
  with pd.option_context('display.width', 250, 'display.max_columns', None):
    print(R[show].to_string(index=False, float_format=lambda x: '%.4g' % x))
  for s, total in [('faster', (R.set == 'faster').sum()), ('slower', (R.set == 'slower').sum())]:
    k = int(R.loc[R.set == s, 'confirmed'].sum())
    word = 'confirmed' if args.setup == 'primary' else 'significant (secondary, not a confirmation)'
    print(f'{s}: {k} of {total} pairs {word} on B&B time (Holm, alpha {ALPHA})')
  if args.setup == 'solgiven':
    print('These are secondary results (not pre-registered); "confirmed" here only means p_holm < 0.05.')
  print(f'Wrote {args.out}')
  if clock_runs:
    print(f'Wrote {runs_out} (clock of each B&B run)')


if __name__ == '__main__':
  main()
