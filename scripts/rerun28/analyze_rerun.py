#!/usr/bin/env python3
"""
Pre-registered analysis of the rerun of 28 (instance, disj_terms) pairs.
See scripts/rerun28/README.md for the plan; this script implements it as written there.

Usage:
  python3 analyze_rerun.py RESULTS_DIR [--pairs pairs.csv] [--out rerun28_results.csv]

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
"""
import argparse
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
BB_STRATEGY = 8728  # 536 (the screen) + use_best_bound (8192); see README, "Runs"
GUROBI_MAJOR = '14'  # the rerun uses Gurobi 14 (the screen used 10.0.3); see README, "Gurobi version"
TIMEOUT_TOL = 1e-3  # relative: a time >= (1 - tol) * limit counts as reaching the limit


def parse_times(s):
  """Parse a ';'-separated list of times, as written in the ALL ... columns."""
  if s is None or (isinstance(s, float) and np.isnan(s)):
    return None
  vals = [v for v in str(s).split(';') if v.strip() != '']
  try:
    return np.array([float(v) for v in vals])
  except ValueError:
    return None


def cuts_not_added(r, name='NUM_CUTS_NOT_ADDED'):
  """
  Columns of a results row named ... NUM_CUTS_NOT_ADDED that are non-zero (cuts that the Gurobi user cut
  callback could not add as user cuts), as {column: largest value}. The ALL ... columns hold one value per
  B&B run, separated by ';'. Logs from builds without these columns give {}.
  With name='CUTOFF_NO_SOL': the columns that flag B&B runs that ended with no solution under the cutoff
  from use_best_bound.
  """
  found = {}
  for col in r.index:
    if name not in str(col):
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


def main():
  here = os.path.dirname(os.path.abspath(__file__))
  ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
  ap.add_argument('results_dir')
  ap.add_argument('--pairs', default=os.path.join(here, 'pairs.csv'))
  ap.add_argument('--out', default='rerun28_results.csv')
  args = ap.parse_args()

  pairs = pd.read_csv(args.pairs)
  res = read_results(args.results_dir)
  res['inst'] = res['INSTANCE'].astype(str).str.replace('_presolved', '', regex=False)
  print(f'scipy {scipy.__version__}; read {res["_file"].nunique()} result files')

  rows = []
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
        'bb_strategy': BB_STRATEGY, 'bb_timelimit': float(pr.bb_timelimit)}
    for col, want in checks.items():
      if col in r.index and float(r[col]) != float(want):
        rec['notes'] += f'{col}={r[col]} (expected {want}); '
    # Warnings that the Gurobi code writes to the job's log.out (see README, "Code version")
    log_out = os.path.join(os.path.dirname(r['_file']), 'log.out')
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
      k = log_text.count('No feasible solution found with the cutoff')
      if k > 0:
        rec['notes'] += f'{k} runs found no solution under the use_best_bound cutoff (ip_obj may be too strong; rerun without it); '
      k = log_text.count('beyond the cutoff from use_best_bound')
      if k > 0:
        rec['notes'] += f'MIP start beyond the cutoff in {k} runs; '
    else:
      rec['notes'] += 'no log.out; '
    not_added = cuts_not_added(r)
    if not_added:
      rec['notes'] += 'NUM_CUTS_NOT_ADDED > 0 (' + ', '.join(f'{c}: {v}' for c, v in not_added.items()) + '); '
    no_sol = cuts_not_added(r, 'CUTOFF_NO_SOL')
    if no_sol:
      rec['notes'] += 'CUTOFF_NO_SOL > 0 (' + ', '.join(f'{c}: {v}' for c, v in no_sol.items()) + '); '
    rec['gurobi_version'] = r.get('gurobi_version', '')
    if not str(rec['gurobi_version']).startswith(GUROBI_MAJOR + '.'):
      rec['notes'] += f"Gurobi {rec['gurobi_version']} (expected {GUROBI_MAJOR}.x); "
    rec['vpc_version'] = r.get('vpc_version', '')

    num_vpc = float(r.get('NUM VPC', 0) or 0)
    gen = float(r.get('VPC_GEN_TIME', np.nan))
    rec.update(num_vpc=int(num_vpc), screen_num_vpc=pr.screen_num_vpc, gen_time=gen, screen_gen_time=pr.screen_gen_time)
    a = parse_times(r.get('ALL REF TIME'))
    b = parse_times(r.get('ALL REF+V TIME'))
    if num_vpc <= 0 or a is None or b is None:
      # runBBTests skips both arms when no VPCs are generated
      rec.update(p=1.0, n=0, status='no cuts' if num_vpc <= 0 else 'no times')
      rows.append(rec)
      continue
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
    p_gen, _, _ = wilcoxon_one_sided(delta_gen, alt)

    rec.update(status='ok', n=n, n_nonzero=n_used, method=method, p=p, p_incl_gen=p_gen,
        speedup=float(np.exp(delta.mean())),
        speedup_incl_gen=float(np.exp(delta_gen.mean())),
        vpc_wins=int((b < a).sum()), vpc_losses=int((b > a).sum()),
        ref_gm=float(np.exp(np.log(a).mean())), vpc_gm=float(np.exp(np.log(b).mean())),
        ref_timeouts=int(a_to.sum()), vpc_timeouts=int(b_to.sum()))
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
  show = ['set', 'group', 'instance', 'd', 'status', 'n', 'speedup', 'speedup_incl_gen', 'vpc_wins',
      'ref_timeouts', 'vpc_timeouts', 'p', 'p_holm', 'confirmed', 'p_holm_incl_gen', 'confirmed_incl_gen',
      'num_vpc', 'screen_num_vpc', 'gen_time', 'screen_gen_time', 'screen_speedup', 'notes']
  show = [c for c in show if c in R]
  with pd.option_context('display.width', 250, 'display.max_columns', None):
    print(R[show].to_string(index=False, float_format=lambda x: '%.4g' % x))
  for s, total in [('faster', (R.set == 'faster').sum()), ('slower', (R.set == 'slower').sum())]:
    k = int(R.loc[R.set == s, 'confirmed'].sum())
    print(f'{s}: {k} of {total} pairs confirmed on B&B time (Holm, alpha {ALPHA})')
  print(f'Wrote {args.out}')


if __name__ == '__main__':
  main()
