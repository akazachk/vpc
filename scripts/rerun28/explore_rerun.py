#!/usr/bin/env python3
"""
Exploratory effect sizes for the 28-pair rerun (issue #159). NOT pre-registered: the headline result stays
analyze_rerun.py's one-sided Wilcoxon test with Holm per set on the primary setup ("confirmed").

Usage:
  python3 explore_rerun.py PRIMARY_DIR [--solgiven SOLGIVEN_DIR] [--out rerun28_explore.csv]
      [--pooled-out rerun28_explore_pooled.csv] [--boot 10000] [--seed 7919]

PRIMARY_DIR and SOLGIVEN_DIR are the results folders that analyze_rerun.py reads. The solgiven setup takes
its generation times from the primary run, as analyze_rerun.py --primary does.

Per pair and setup, for three measures:
  time       B&B time, censored at the time limit as in analyze_rerun.py
  time_gen   B&B time with the VPC generation time added to the VPC arm
  work       Gurobi work units, over the seeds where neither run reached the time limit (vpc built at or
             after #154; blank otherwise)
it writes, with speedup = no-cut / VPC (above 1: VPCs faster):
  n_<m>, speedup_gm_<m>    seeds used, geometric mean of the per-seed speedups (as analyze_rerun.py)
  ci_lo_<m>, ci_hi_<m>     95% percentile bootstrap CI of the geometric mean, resampling seeds
  speedup_hl_<m>           Hodges-Lehmann estimate (median of the Walsh averages of the log speedups)
  p_dir_<m>                one-sided Wilcoxon p in the pair's pre-registered direction (faster set: VPC
                           faster; slower set: VPC slower), raw
  p_two_<m>, p_two_holm_<m>  two-sided Wilcoxon p, raw and Holm-adjusted over all pairs with data in that
                           setup, so pairs that moved against the screen's direction count too
  wins_<m>, losses_<m>     seeds where VPC was faster / slower
plus ref_timeouts and vpc_timeouts, and, for the time measure, p_holm and confirmed computed exactly as
analyze_rerun.py does (one-sided, Holm per set), so the pre-registered result sits next to the rest. Pairs
with no VPCs (runBBTests then skips both arms) have status "no cuts" and no data. Time-limited runs are
censored, so a pair with timeouts in either arm has a speedup that is only a bound (censored = True).

Pooled view (second file), per setup, set and measure: the average log speedup across the pairs with data,
reported as a speedup, with a two-level bootstrap 95% CI (resample pairs, then seeds within each pair). It
says how large an average effect over the pairs in that set could be, not that any one pair has it. Variants:
"all" (every pair with data) and "no_timeouts" (time measures only: leaving out pairs with any run at the time
limit). Also the number of pairs whose geometric-mean speedup is above and below 1.
"""
import argparse
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import analyze_rerun as ar  # noqa: E402

MEASURES = ['time', 'time_gen', 'work']


def walsh_median(d):
  """Hodges-Lehmann estimate: median of the Walsh averages (d_i + d_j) / 2, i <= j."""
  i, j = np.triu_indices(len(d))
  return float(np.median((d[i] + d[j]) / 2.))


def boot_ci(d, rng, nboot):
  """95% percentile bootstrap CI of the mean of d, resampling its entries."""
  if len(d) < 2:
    return np.nan, np.nan
  idx = rng.integers(0, len(d), size=(nboot, len(d)))
  means = d[idx].mean(axis=1)
  return float(np.percentile(means, 2.5)), float(np.percentile(means, 97.5))


def stats(d, alt, rng, nboot):
  """Effect-size columns for one vector of log speedups (no-cut / VPC)."""
  if d is None or len(d) == 0:
    return dict(n=0)
  d = np.asarray(d, dtype=float)
  lo, hi = boot_ci(d, rng, nboot)
  p_dir, _, _ = ar.wilcoxon_one_sided(d, alt)
  p_two, _, _ = ar.wilcoxon_one_sided(d, 'two-sided')
  return dict(n=len(d), speedup_gm=float(np.exp(d.mean())), ci_lo=float(np.exp(lo)), ci_hi=float(np.exp(hi)),
      speedup_hl=float(np.exp(walsh_median(d))), p_dir=p_dir, p_two=p_two,
      wins=int((d > 0).sum()), losses=int((d < 0).sum()))


def pair_deltas(r, lim, gen):
  """Per-seed log speedups for each measure, and the timeout counts; None when the pair has no data."""
  num_vpc = pd.to_numeric(r.get('NUM VPC', 0), errors='coerce')
  if not np.isfinite(num_vpc):
    return 'incomplete row', None, None
  a = ar.parse_times(r.get('ALL REF TIME'))
  b = ar.parse_times(r.get('ALL REF+V TIME'))
  if num_vpc <= 0 or a is None or b is None:
    return ('no cuts' if num_vpc <= 0 else 'no times'), None, None
  n = min(len(a), len(b))
  a, b = a[:n], b[:n]
  # the same censoring and guard as analyze_rerun.py
  a_to = a >= (1 - ar.TIMEOUT_TOL) * lim
  b_to = b >= (1 - ar.TIMEOUT_TOL) * lim
  a = np.maximum(np.where(a_to, lim, a), 1e-3)
  b = np.maximum(np.where(b_to, lim, b), 1e-3)
  deltas = {'time': np.log(a) - np.log(b)}
  deltas['time_gen'] = np.log(a) - np.log(b + gen) if np.isfinite(gen) else None
  wa = ar.parse_work(r.get('ALL REF WORK'), n)
  wb = ar.parse_work(r.get('ALL REF+V WORK'), n)
  deltas['work'] = None
  if wa is not None and wb is not None:
    both = np.isfinite(wa) & np.isfinite(wb) & (wa > 0) & (wb > 0) & ~(a_to | b_to)
    if both.sum() > 0:
      deltas['work'] = np.log(wa[both]) - np.log(wb[both])
  return 'ok', deltas, dict(ref_timeouts=int(a_to.sum()), vpc_timeouts=int(b_to.sum()), num_vpc=int(num_vpc))


def pick(res, inst, d):
  sub = res[(res.inst == inst) & (res.disj_terms == d)]
  return None if len(sub) == 0 else sub.iloc[-1]


def load(path):
  res = ar.read_results(path)
  res['inst'] = res['INSTANCE'].astype(str).str.replace('_presolved', '', regex=False)
  return res


def main():
  here = os.path.dirname(os.path.abspath(__file__))
  ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
  ap.add_argument('primary_dir')
  ap.add_argument('--solgiven', default=None, help='the solgiven run\'s results folder')
  ap.add_argument('--pairs', default=os.path.join(here, 'pairs.csv'))
  ap.add_argument('--out', default='rerun28_explore.csv')
  ap.add_argument('--pooled-out', default='rerun28_explore_pooled.csv')
  ap.add_argument('--boot', type=int, default=10000, help='bootstrap resamples (default 10000)')
  ap.add_argument('--seed', type=int, default=7919, help='bootstrap random seed (default 7919)')
  args = ap.parse_args()

  pairs = pd.read_csv(args.pairs)
  rng = np.random.default_rng(args.seed)
  prim = load(args.primary_dir)
  setups = [('primary', prim)]
  if args.solgiven:
    setups.append(('solgiven', load(args.solgiven)))

  rows, kept = [], {}  # kept[(setup, set, measure)] = list of (instance, deltas, censored)
  for setup, res in setups:
    for pr in pairs.itertuples():
      alt = 'greater' if pr.set == 'faster' else 'less'
      rec = dict(setup=setup, set=pr.set, instance=pr.instance, d=pr.disj_terms, bb_timelimit=pr.bb_timelimit)
      r = pick(res, pr.instance, pr.disj_terms)
      if r is None:
        rec['status'] = 'missing'
        rows.append(rec)
        continue
      pr_row = pick(prim, pr.instance, pr.disj_terms)  # generation time always from the primary run
      gen = float(pr_row.get('VPC_GEN_TIME', np.nan)) if pr_row is not None else np.nan
      status, deltas, extra = pair_deltas(r, float(pr.bb_timelimit), gen)
      rec['status'] = status
      if deltas is None:
        rows.append(rec)
        continue
      rec.update(extra)
      rec['censored'] = extra['ref_timeouts'] + extra['vpc_timeouts'] > 0
      rec['gen_time'] = gen
      for m in MEASURES:
        st = stats(deltas[m], alt, rng, args.boot)
        rec.update({f'{k}_{m}': v for k, v in st.items()})
        if deltas[m] is not None and len(deltas[m]) > 0:
          kept.setdefault((setup, pr.set, m), []).append((pr.instance, np.asarray(deltas[m]), rec['censored']))
      rows.append(rec)

  R = pd.DataFrame(rows)
  for setup, _ in setups:
    s = R.setup == setup
    for m in MEASURES:
      col = f'p_two_{m}'
      if col not in R:
        continue
      ok = s & R[col].notna()
      R.loc[ok, f'p_two_holm_{m}'] = ar.holm(R.loc[ok, col].values)
    # the pre-registered computation (analyze_rerun.py): one-sided time p, Holm per set, missing pairs as p = 1
    for st in ['faster', 'slower']:
      m = s & (R.set == st)
      p = R.loc[m, 'p_dir_time'].fillna(1.0).values if 'p_dir_time' in R else np.ones(m.sum())
      R.loc[m, 'p_holm'] = ar.holm(p)
  R['confirmed'] = R['p_holm'] < ar.ALPHA
  R.to_csv(args.out, index=False)

  pooled = []
  for (setup, st, m), lst in sorted(kept.items()):
    variants = [('all', lst)]
    if m != 'work':
      variants.append(('no_timeouts', [x for x in lst if not x[2]]))
    for var, L in variants:
      if not L:
        continue
      means = np.array([d.mean() for _, d, _ in L])
      boots = np.empty(args.boot)
      for k in range(args.boot):
        pick_pairs = rng.integers(0, len(L), size=len(L))
        boots[k] = np.mean([L[i][1][rng.integers(0, len(L[i][1]), size=len(L[i][1]))].mean() for i in pick_pairs])
      pooled.append(dict(setup=setup, set=st, measure=m, variant=var, n_pairs=len(L),
          speedup=float(np.exp(means.mean())), ci_lo=float(np.exp(np.percentile(boots, 2.5))),
          ci_hi=float(np.exp(np.percentile(boots, 97.5))),
          pairs_vpc_faster=int((means > 0).sum()), pairs_vpc_slower=int((means < 0).sum())))
  P = pd.DataFrame(pooled)
  P.to_csv(args.pooled_out, index=False)

  print('=== EXPLORATORY (not pre-registered; the headline is analyze_rerun.py\'s "confirmed")')
  show = ['setup', 'set', 'instance', 'd', 'status', 'confirmed', 'speedup_gm_time', 'ci_lo_time', 'ci_hi_time',
      'speedup_hl_time', 'p_dir_time', 'p_two_time', 'p_two_holm_time', 'speedup_gm_time_gen', 'p_two_time_gen',
      'speedup_gm_work', 'ci_lo_work', 'ci_hi_work', 'p_two_work', 'ref_timeouts', 'vpc_timeouts']
  show = [c for c in show if c in R]
  with pd.option_context('display.width', 250, 'display.max_columns', None, 'display.max_rows', None,
      'display.float_format', '{:.4g}'.format):
    print(R[show].to_string(index=False))
    print()
    print('=== POOLED: average speedup across the pairs in each set (two-level bootstrap 95% CI)')
    print(P.to_string(index=False))
  print(f'\nWrote {args.out} and {args.pooled_out}')


if __name__ == '__main__':
  main()
