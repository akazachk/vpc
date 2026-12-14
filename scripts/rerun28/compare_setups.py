#!/usr/bin/env python3
"""
Per-pair comparison of the two setups of the rerun (README, "Second setup: optimal solution given").

Usage:
  python3 compare_setups.py rerun28_results.csv rerun28-solgiven_results.csv [--out rerun28_compare.csv]

Inputs are the tables that analyze_rerun.py writes for the primary setup (536, no start) and for the
solgiven setup (8728: same pairs, seeds and cuts, with the optimal solution given to Gurobi).
Only the primary setup's "confirmed" is the pre-registered result; the solgiven columns are secondary.

For each pair it prints the speedups and Holm-adjusted p-values of both setups, the time limits each arm hit,
how much the start alone sped up each arm (geometric mean of B&B times, primary / solgiven), and a category:
  both       the effect is significant in both setups (primary: confirmed; solgiven: p_holm < 0.05)
  primary    significant without the start only: the effect is tied to Gurobi finding the solution
             (faster set: the cuts helped mostly by leading to the solution sooner)
  solgiven   significant with the start only: the effect is on proving optimality and was hidden by the
             search for the solution
  neither    significant in neither setup
"""
import argparse
import sys

import numpy as np
import pandas as pd

ALPHA = 0.05
KEY = ['set', 'instance', 'd']


def main():
  ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
  ap.add_argument('primary_csv')
  ap.add_argument('solgiven_csv')
  ap.add_argument('--out', default='rerun28_compare.csv')
  args = ap.parse_args()

  P = pd.read_csv(args.primary_csv)
  S = pd.read_csv(args.solgiven_csv)
  for name, df in [('primary', P), ('solgiven', S)]:
    if df.duplicated(KEY).any():
      sys.exit(f'{name} table has more than one row for a pair')
  cols = ['status', 'speedup', 'speedup_incl_gen', 'p', 'p_holm', 'ref_gm', 'vpc_gm', 'ref_timeouts',
      'vpc_timeouts', 'num_vpc', 'notes']
  for df in (P, S):
    for c in cols:
      if c not in df:
        df[c] = np.nan
  M = P[KEY + ['group'] + cols + ['confirmed']].merge(S[KEY + cols], on=KEY, how='outer',
      suffixes=('_pri', '_sol'), indicator=True)
  missing = M[M['_merge'] != 'both']
  if len(missing):
    print('*** WARNING: pairs in only one table:\n' + missing[KEY + ['_merge']].to_string(index=False))

  sig_p = M['confirmed'].fillna(False).astype(bool)
  sig_s = (M['p_holm_sol'] < ALPHA).fillna(False)
  M['category'] = np.select([sig_p & sig_s, sig_p & ~sig_s, ~sig_p & sig_s], ['both', 'primary', 'solgiven'],
      'neither')
  M['start_speedup_no_cut'] = M['ref_gm_pri'] / M['ref_gm_sol']
  M['start_speedup_vpc'] = M['vpc_gm_pri'] / M['vpc_gm_sol']
  same_cuts = (M['num_vpc_pri'] == M['num_vpc_sol']) | M['num_vpc_pri'].isna() | M['num_vpc_sol'].isna()
  M['same_cut_count'] = same_cuts

  out = M.drop(columns=['_merge'])
  out.to_csv(args.out, index=False)
  show = KEY + ['status_pri', 'status_sol', 'speedup_pri', 'speedup_sol', 'p_holm_pri', 'confirmed', 'p_holm_sol',
      'category', 'ref_timeouts_pri', 'vpc_timeouts_pri', 'ref_timeouts_sol', 'vpc_timeouts_sol',
      'start_speedup_no_cut', 'start_speedup_vpc', 'same_cut_count']
  print('=== Primary (pre-registered) vs. solgiven (secondary: optimal solution given, not pre-registered)')
  with pd.option_context('display.width', 250, 'display.max_columns', None):
    print(out[show].to_string(index=False, float_format=lambda x: '%.4g' % x))
  for s in ['faster', 'slower']:
    m = out['set'] == s
    counts = out.loc[m, 'category'].value_counts()
    print(f'{s}: ' + ', '.join(f'{k} {int(counts.get(k, 0))}' for k in ['both', 'primary', 'solgiven', 'neither']))
  if not same_cuts.all():
    print('*** WARNING: some pairs have different cut counts in the two setups (see same_cut_count)')
  print(f'Wrote {args.out}')


if __name__ == '__main__':
  main()
