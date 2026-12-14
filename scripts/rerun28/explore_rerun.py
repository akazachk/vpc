#!/usr/bin/env python3
"""
Exploratory effect sizes for the 28-pair rerun (issue #159). NOT pre-registered: the headline result stays
analyze_rerun.py's one-sided Wilcoxon test with Holm per set on the primary setup ("confirmed").

Usage:
  python3 explore_rerun.py PRIMARY_DIR [--solgiven SOLGIVEN_DIR] [--pairs pairs.csv] [--out rerun28_explore.csv]
      [--pooled-out rerun28_explore_pooled.csv] [--boot 10000] [--seed 7919]

PRIMARY_DIR and SOLGIVEN_DIR are the results folders that analyze_rerun.py reads. The solgiven setup takes
its generation times from the primary run, as analyze_rerun.py --primary does.

Per pair and setup, for three measures:
  time       B&B time, censored at the time limit as in analyze_rerun.py
  time_gen   B&B time with the VPC generation time added to the VPC arm
  work       Gurobi work units, over the seeds where neither run reached the time limit (vpc built at or
             after #154; blank otherwise). Those left-out seeds are often the ones where the losing arm did
             worst, so on a pair with timeouts the work speedup can point the other way from the time speedup;
             read work on such pairs (censored = True) with care
it writes, with speedup = no-cut / VPC (above 1: VPCs faster):
  n_<m>, speedup_gm_<m>    seeds used, geometric mean of the per-seed speedups (as analyze_rerun.py)
  ci_lo_<m>, ci_hi_<m>     approximate 95% percentile bootstrap CI of the geometric mean, resampling seeds
                           (with 20 seeds such intervals run a little narrow)
  speedup_hl_<m>           Hodges-Lehmann estimate (median of the Walsh averages of the log speedups)
  p_dir_<m>                one-sided Wilcoxon p in the pair's pre-registered direction (faster set: VPC
                           faster; slower set: VPC slower), raw
  p_two_<m>, p_two_holm_<m>  two-sided Wilcoxon p, raw and Holm-adjusted over all pairs with data in that
                           setup, so pairs that moved against the screen's direction count too
  wins_<m>, losses_<m>     seeds where VPC was faster / slower
plus ref_timeouts and vpc_timeouts, and p_holm computed exactly as analyze_rerun.py does (one-sided time p,
Holm per set). For the primary setup that gives confirmed, the pre-registered result; for solgiven it gives
significant_secondary (analyze_rerun.py's "significant (secondary, not a confirmation)") and confirmed is
blank. Pairs with no VPCs (runBBTests then skips both arms) have status "no cuts" and no data. Time-limited
runs are censored at the limit (censored = True): if only VPC runs hit it, the speedup is an upper bound; if
only no-cut runs did, a lower bound; if both arms did, it is neither.

Pooled view (second file), per setup, set and measure: the average log speedup across the pairs with data,
reported as a speedup, with two 95% bootstrap CIs:
  ci_lo_pairs, ci_hi_pairs   two-level (resample pairs, then seeds within each pair): for the average over
                             pairs like these; for these exact pairs it is conservative, often much wider
  ci_lo_seeds, ci_hi_seeds   seeds only (the same pairs, seeds resampled within each): for the average over
                             these exact pairs
Neither says that any one pair has the average effect. Each pair counts once, whatever its number of seeds.
Variants: "all" (every pair with data) and "no_timeouts" (leaving out pairs with any run at the time limit;
this drops pairs by their outcome, so it is a sensitivity check, not a bound). Also the number of pairs whose
geometric-mean speedup is above and below 1. Each per-pair and pooled block uses its own random stream from
--seed and its key, so its numbers do not change when other pairs or the other setup are added.
"""
import argparse
import os
import sys
import zlib

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import analyze_rerun as ar  # noqa: E402

MEASURES = ['time', 'time_gen', 'work']


def walsh_median(d):
  """Hodges-Lehmann estimate: median of the Walsh averages (d_i + d_j) / 2, i <= j."""
  i, j = np.triu_indices(len(d))
  return float(np.median((d[i] + d[j]) / 2.))


def stream(seed, *key):
  """A random stream for one block, from the seed and a key, so blocks do not depend on each other."""
  return np.random.default_rng([seed, zlib.crc32('|'.join(map(str, key)).encode())])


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
        st = stats(deltas[m], alt, stream(args.seed, setup, pr.instance, pr.disj_terms, m), args.boot)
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
  prim_rows = R.setup == 'primary'
  R['confirmed'] = np.where(prim_rows, R['p_holm'] < ar.ALPHA, None)
  R['significant_secondary'] = np.where(~prim_rows, R['p_holm'] < ar.ALPHA, None)
  R.to_csv(args.out, index=False)

  pooled = []
  for (setup, st, m), lst in sorted(kept.items()):
    variants = [('all', lst), ('no_timeouts', [x for x in lst if not x[2]])]
    for var, L in variants:
      if not L:
        continue
      rng = stream(args.seed, 'pooled', setup, st, m, var)
      means = np.array([d.mean() for _, d, _ in L])
      two = np.empty(args.boot)
      for k in range(args.boot):
        pick_pairs = rng.integers(0, len(L), size=len(L))
        two[k] = np.mean([L[i][1][rng.integers(0, len(L[i][1]), size=len(L[i][1]))].mean() for i in pick_pairs])
      seeds = np.zeros(args.boot)
      for _, d, _ in L:
        seeds += d[rng.integers(0, len(d), size=(args.boot, len(d)))].mean(axis=1)
      seeds /= len(L)
      pooled.append(dict(setup=setup, set=st, measure=m, variant=var, n_pairs=len(L),
          speedup=float(np.exp(means.mean())),
          ci_lo_pairs=float(np.exp(np.percentile(two, 2.5))), ci_hi_pairs=float(np.exp(np.percentile(two, 97.5))),
          ci_lo_seeds=float(np.exp(np.percentile(seeds, 2.5))), ci_hi_seeds=float(np.exp(np.percentile(seeds, 97.5))),
          pairs_vpc_faster=int((means > 0).sum()), pairs_vpc_slower=int((means < 0).sum())))
  P = pd.DataFrame(pooled)
  P.to_csv(args.pooled_out, index=False)

  print('=== EXPLORATORY (not pre-registered; the headline is analyze_rerun.py\'s "confirmed", primary setup only)')
  show = ['setup', 'set', 'instance', 'd', 'status', 'confirmed', 'significant_secondary', 'censored', 'speedup_gm_time', 'ci_lo_time', 'ci_hi_time',
      'speedup_hl_time', 'p_dir_time', 'p_two_time', 'p_two_holm_time', 'speedup_gm_time_gen', 'p_two_time_gen',
      'speedup_gm_work', 'ci_lo_work', 'ci_hi_work', 'p_two_work', 'ref_timeouts', 'vpc_timeouts']
  show = [c for c in show if c in R]
  with pd.option_context('display.width', 250, 'display.max_columns', None, 'display.max_rows', None,
      'display.float_format', '{:.4g}'.format):
    print(R[show].to_string(index=False))
    print()
    print('=== POOLED: average speedup across the pairs in each set (95% CIs: _pairs two-level, _seeds these pairs)')
    print(P.to_string(index=False))
  print(f'\nWrote {args.out} and {args.pooled_out}')


if __name__ == '__main__':
  main()
