#!/usr/bin/env python3
"""
Compare the no-cut baseline (baseline_check.sh: 2 seeds, no cuts, current Gurobi build) with the
screen's no-cut times (Gurobi 10.0.3, 7 seeds), pair by pair, and flag pairs whose baseline moved
enough to matter for the rerun. Not part of the pre-registered test.

Usage: python3 compare_baseline.py RESULTS_DIR [--pairs pairs.csv] [--out baseline28_compare.csv]

Exits with status 1 when any pair has no baseline times (flags "missing", "no times" or "too few
times"): then the check measured nothing for that pair, and the comparison means nothing (issue #145).

Flags:
  missing        no results row for the pair's instance
  no times       a results row with no no-cut B&B times (B&B did not run, or the job stopped before the end
                 and left only the parameters it writes at the start)
  too few times  fewer no-cut times than the row's bb_runs (a safeguard; a finished row has all of them)
  timeout        a baseline run reached the pair's time limit (the rerun's no-cut arm would be censored)
  <10s           a baseline run took under 10 s (below the screen's 10 s selection threshold)
  x3             the geometric mean moved by more than a factor of 3 from the screen's mean
"""
import argparse, glob, os, sys
import numpy as np
import pandas as pd

def main():
  here = os.path.dirname(os.path.abspath(__file__))
  ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
  ap.add_argument('results_dir')
  ap.add_argument('--pairs', default=os.path.join(here, 'pairs.csv'))
  ap.add_argument('--out', default='baseline28_compare.csv')
  args = ap.parse_args()
  pairs = pd.read_csv(args.pairs)
  files = sorted(glob.glob(os.path.join(args.results_dir, '**', 'vpc-rerun28.csv'), recursive=True))
  if not files:
    sys.exit(f'No vpc-rerun28.csv files under {args.results_dir}')
  res = pd.concat([pd.read_csv(f, header=1, low_memory=False).assign(_file=f) for f in files], ignore_index=True)
  res['inst'] = res['INSTANCE'].astype(str).str.replace('_presolved', '', regex=False)
  versions = sorted(set(res.get('gurobi_version', pd.Series(dtype=str)).dropna().astype(str)))
  print(f'Gurobi version(s) in the baseline results: {", ".join(versions)}')
  rows = []
  for pr in pairs.itertuples():
    lim = float(pr.bb_timelimit)
    rec = dict(set=pr.set, instance=pr.instance, d=pr.disj_terms, limit=lim,
        screen_ref_mean=pr.screen_ref_mean, screen_ref_timeouts=pr.screen_ref_timeouts,
        screen_vpc_mean=pr.screen_vpc_mean)
    sub = res[res.inst == pr.instance]
    if len(sub) == 0:
      rec['flags'] = 'missing'
      rows.append(rec)
      continue
    times = [float(v) for v in str(sub.iloc[-1].get('ALL REF TIME', '')).split(';') if v.strip() not in ('', 'nan')]
    if not times:
      rec['flags'] = 'no times'
      rows.append(rec)
      continue
    expected = pd.to_numeric(sub.iloc[-1].get('bb_runs', np.nan), errors='coerce')
    t = np.array(times)
    gm = float(np.exp(np.log(np.maximum(t, 1e-3)).mean()))
    to = int((t >= 0.999 * lim).sum())
    flags = []
    if pd.notna(expected) and len(t) < abs(expected): flags.append('too few times')
    if to > 0: flags.append('timeout')
    if (t < 10).any(): flags.append('<10s')
    ratio = gm / pr.screen_ref_mean if pr.screen_ref_mean > 0 else np.nan
    if ratio > 3 or ratio < 1 / 3: flags.append('x3')
    rec.update(new_times=';'.join(f'{x:.1f}' for x in t), new_gm=gm, new_timeouts=to, ratio_new_to_screen=ratio,
        flags=' '.join(flags))
    rows.append(rec)
  R = pd.DataFrame(rows)
  R.to_csv(args.out, index=False)
  with pd.option_context('display.width', 250, 'display.max_columns', None):
    print(R.to_string(index=False, float_format=lambda x: '%.4g' % x))
  print('Ratio < 1: no-cut runs are faster now than in the screen. Pairs flagged "timeout" or "x3" are the ones to look at')
  print('before launching (time limit, or whether the pair still makes sense). Wrote ' + args.out)
  failed = R[R['flags'].astype(str).str.contains('missing|no times|too few times', regex=True)]
  if len(failed) > 0:
    print(f'*** ERROR: {len(failed)} of {len(R)} pairs have missing or incomplete baseline times: '
        + ', '.join(failed.instance) + '.')
    print('    Look at the log.out files of those jobs (B&B did not run, or a job did not finish). The check failed.')
    sys.exit(1)

if __name__ == '__main__':
  main()
