#!/usr/bin/env python3
"""
Check, before the solgiven setup runs, the two things it gives Gurobi for each pair: the stored optimum
(data/ip_obj.csv, row <instance>_presolved) and the MIP start (<instance>_presolved_gurobi.mst.gz).
Standard library only. prepare_rerun.sh -S solgiven runs it and stops on errors and flags (not on warnings).

Usage:
  python3 check_solgiven.py [--pairs pairs.csv] [--ip-obj data/ip_obj.csv]
                            [--instance-dir ~/instances] [--solution-dir ~/solutions] [--out file.csv]

What strategy 8728 does with them (src/test/GurobiHelper.cpp, use_best_bound, since #136): Gurobi reads the
.mst file as a MIP start, and with stored optimum z and t = 1e-9 * max(1, |z|) (bestBoundTolerance in
include/test/BBHelper.hpp) it sets Cutoff = z + t and BestBdStop = z - t (for a minimization model; mirrored
for maximization). Gurobi discards every solution worse than the cutoff, the start included, and stops once
its dual bound reaches z - t. So, in the model's sense (minimize or maximize):
  - a stored value better than the optimum by more than t makes the cutoff remove the optimum: every run
    ends with no solution (CUTOFF_NO_SOL = 1 in the results);
  - a start worse than the stored value by more than t is rejected by the cutoff, so the runs have to find a
    solution themselves (the primal side comes back);
  - a stored value worse than the optimum changes nothing: BestBdStop never fires before optimality is
    proven, and the optimal start stays under the cutoff.
The check computes the objective value of the MIP start on the presolved model (objective row of the MPS
file, with its constant) and compares it with the stored value.
  ERROR missing instance or solution file.                                    (always stops prepare_rerun.sh)
  FLAG  start_worse: the start's value is worse than the stored value by more than t: the start is not
        optimal (the cutoff rejects it), or the stored value is better than the optimum (the cutoff removes
        the optimum). Find out which.
        no_ip_obj, starred (best found, not proven; #112), unreadable start, start naming variables the
        model does not have, or a stored value that looks rounded when the start's value cannot be
        computed and the rounding could exceed t, or any stored value with a decimal part in that case whose
        last shown decimal is worth more than t (unverified: a full unit in that decimal, above t).
                                                       (stops prepare_rerun.sh unless -F is given)
  WARN  start_better: the start's value is better than the stored value by more than 1e-6 (relative): the
        stored value is not the optimum, but it is worse than it, so the cutoff keeps the start and
        BestBdStop never fires early: the runs are not affected.
        rounded: the value looks rounded (the rules of scripts/ip_obj/build_list.py, or the #112 list) but
        agrees with the start. unverified: the start leaves out variables with objective coefficients (a
        .mst file may hold only the integer variables), so its value cannot be computed; the stored value
        is a whole number that does not look rounded, or a full unit in its last shown decimal is at most t,
        so the cutoff cannot remove the optimum. Any other stored value is flagged (as above).
                                                       (printed; does not stop prepare_rerun.sh)
Exit status: 0 nothing flagged (warnings allowed), 3 flags but no errors, 1 errors.
"""
import argparse
import bz2
import csv
import decimal
import gzip
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', 'ip_obj'))
try:
  from build_list import classify  # noqa: E402  (rules for values that look rounded)
except Exception:  # pragma: no cover
  classify = None

AGREE_TOL = 1e-6    # relative; differences below this are rounding of the start's values


def cutoff_tol(z):
  """t in Cutoff = z + t and BestBdStop = z - t (bestBoundTolerance in include/test/BBHelper.hpp)."""
  return 1e-9 * max(1., abs(z))


def rounding_error(text, near_int=False):
  """Largest error of the shown value: a full unit in its last shown decimal, since some stored values were
  cut off rather than rounded (mas074 stored 11801.18572, optimum 11801.185728999995). For a value just off an
  integer (near_int, e.g. noswot -41.00000885 for -41), at least its distance to that integer."""
  try:
    t = text.strip().rstrip('*')
    exp = decimal.Decimal(t).as_tuple().exponent
    if not isinstance(exp, int):
      return float('inf')
    err = 10.0 ** exp
    if near_int:
      v = float(t)
      err = max(err, abs(v - round(v)))
    return err
  except (decimal.InvalidOperation, AttributeError, OverflowError, ValueError):
    return float('inf')


def open_text(path):
  if path.endswith('.gz'):
    return gzip.open(path, 'rt', errors='replace')
  if path.endswith('.bz2'):
    return bz2.open(path, 'rt', errors='replace')
  return open(path, errors='replace')


def find_file(base, exts):
  for e in exts:
    if os.path.isfile(base + e):
      return base + e
  return None


def read_mps_objective(path):
  """Objective of an MPS file: (sense 1 min / -1 max, {column: coefficient}, constant, column names)."""
  sense, obj_row, section = 1, None, None
  coef, cols, const = {}, set(), 0.
  in_sense = False
  with open_text(path) as fh:
    for line in fh:
      if not line.strip() or line.startswith('*'):
        continue
      tok = line.split()
      if not line[0].isspace():
        section = tok[0].upper()
        in_sense = section == 'OBJSENSE'
        if in_sense and len(tok) > 1:
          sense = -1 if tok[1].upper().startswith('MAX') else 1
          in_sense = False
        if section == 'ENDATA':
          break
        continue
      if in_sense:
        sense = -1 if tok[0].upper().startswith('MAX') else 1
        in_sense = False
        continue
      if section == 'ROWS':
        if tok[0].upper() == 'N' and obj_row is None:
          obj_row = tok[1]
      elif section == 'COLUMNS':
        if 'MARKER' in line:
          continue
        col = tok[0]
        cols.add(col)
        for k in range(1, len(tok) - 1, 2):
          if tok[k] == obj_row:
            coef[col] = coef.get(col, 0.) + float(tok[k + 1])
      elif section == 'RHS':
        rest = tok[1:] if len(tok) % 2 == 1 else tok  # the RHS set name may be left out
        for k in range(0, len(rest) - 1, 2):
          if rest[k] == obj_row:
            const = -float(rest[k + 1])  # MPS convention: the objective row's RHS is minus the constant
  return sense, coef, const, cols


def read_mst(path):
  vals = {}
  with open_text(path) as fh:
    for line in fh:
      s = line.strip()
      if not s or s.startswith('#'):
        continue
      tok = s.split()
      if len(tok) < 2:
        continue
      vals[tok[0]] = float(tok[1])
  return vals


def read_ip_obj(path):
  rows = {}
  with open(path, encoding='utf-8-sig', newline='') as f:
    for r in csv.reader(f):
      if r and r[0] and r[0] != 'INSTANCE' and len(r) > 1:
        rows[r[0]] = r[1].strip()
  return rows


def read_rounded_list(path):
  out = {}
  if not os.path.isfile(path):
    return out
  with open(path, newline='') as f:
    for r in csv.DictReader(f):
      out[r['instance']] = r.get('stored_value', '').strip()
  return out


def num(text):
  try:
    x = float(text.rstrip('*'))
    return x if math.isfinite(x) else None
  except (AttributeError, ValueError):
    return None


def check_pair(pr, ip_rows, rounded, inst_dir, sol_dir):
  """Returns dict with status ('ok', 'flag', 'error'), flags, notes and values."""
  name = os.path.basename(pr['path'])           # e.g., prod1_presolved
  orig = pr['instance']
  parts = pr['path'].split('/')
  rel = '/'.join(parts[1:])                     # as prepare_rerun.sh: drop the presolved_gurobi/ part
  rec = dict(instance=orig, d=pr['disj_terms'], ip_obj_row=name, flags=[], warnings=[], notes=[], errors=[])
  text = ip_rows.get(name)
  rec['stored'] = text if text is not None else ''
  stored = num(text) if text is not None else None
  if text is None or stored is None:
    rec['flags'].append('no_ip_obj: no usable row %s in ip_obj.csv (Cutoff and BestBdStop are not set)' % name)
  else:
    if text.endswith('*'):
      rec['flags'].append('starred: stored value is the best found, not proven (#112)')
    reasons = classify(text)[0] if classify else []
    if orig in rounded and rounded[orig] == text.rstrip('*'):
      reasons = reasons + ['on #112 list, not re-solved']
    if reasons:
      rec['rounded'] = ', '.join(reasons)
    otext = ip_rows.get(orig)
    if otext is not None and num(otext) is not None and num(otext) != stored:
      rec['notes'].append('original row %s is %s, presolved row is %s (merge_optima.py updates original rows only)'
          % (orig, otext, text))

  mst = os.path.join(sol_dir, rel + '_gurobi.mst.gz')
  mps = find_file(os.path.join(inst_dir, pr['path']), ['.mps', '.mps.gz', '.mps.bz2'])
  rec['mst'] = mst
  if not os.path.isfile(mst):
    rec['errors'].append('missing solution file %s' % mst)
  if mps is None:
    rec['errors'].append('missing instance file %s.mps(.gz/.bz2)' % os.path.join(inst_dir, pr['path']))
  if rec['errors']:
    rec['status'] = 'error'
    return rec

  try:
    sense, coef, const, cols = read_mps_objective(mps)
    start = read_mst(mst)
  except (OSError, EOFError, ValueError) as e:
    rec['flags'].append('unreadable: %s' % e)
    rec['status'] = 'flag'
    return rec
  unknown = [v for v in start if v not in cols]
  missing = [c for c in cols if c not in start]
  if unknown:
    rec['flags'].append('start names %d variables that are not in the model (first: %s): wrong .mst file?'
        % (len(unknown), unknown[0]))
  missing_obj = [c for c in missing if coef.get(c, 0.) != 0.]
  if missing_obj:
    # Gurobi may write only some variables (e.g., the integer ones) to a .mst file; the value of such a start
    # cannot be computed without solving for the rest, so the stored value cannot be checked against it
    msg = ('start gives %d of %d variables, and %d left-out variables have objective coefficients: '
        'its value cannot be computed' % (len(cols) - len(missing), len(cols), len(missing_obj)))
    # A stored value can sit below the optimum (in the model's sense, better) by up to err: a full unit in its
    # last shown decimal for a value that looks rounded, and also for any other value with a decimal part (a
    # value with many decimals can still be cut off by more than t when |z| is small; issue #149). Whole
    # numbers that do not look rounded are taken as exact. If err exceeds t, the cutoff at stored + t could
    # remove the optimum and leave every run without a solution; if err is at most t, the optimum stays under
    # the cutoff. A stored value worse than the optimum is harmless (see the docstring). If the start is not
    # optimal, analyze_rerun.py's checks after the runs show it.
    err = None
    if rec.get('rounded'):
      err = rounding_error(text, near_int='near_int' in rec['rounded'])
      why = 'looks rounded (%s)' % rec['rounded']
    elif stored is not None and stored != math.floor(stored):
      err = rounding_error(text)
      why = 'is shown to %g' % err
    if err is not None:
      tol = cutoff_tol(stored)
      rec['rounding_rel'] = err / max(1., abs(stored))
      if err > tol:
        rec['flags'].append('unverified: stored value %s, so it may be off by up to %.3g, more than the cutoff '
            'tolerance %.3g, and the cutoff could remove the optimum; and %s; give the exact optimum, or check it '
            'another way' % (why, err, tol, msg))
      else:
        rec['warnings'].append('unverified: %s; stored value %s, but off by at most %.3g, within the cutoff '
            'tolerance %.3g, so the cutoff keeps the optimum (no effect on the runs)' % (msg, why, err, tol))
    else:
      rec['warnings'].append('unverified: ' + msg)
  elif stored is not None:
    val = const + math.fsum(c * start.get(col, 0.) for col, c in coef.items())
    rec['start_obj'] = val
    scale = max(abs(stored), 1e-10)
    tol = cutoff_tol(stored)
    diff = sense * (val - stored)  # > 0: the stored value is better than the start's (in the model's sense)
    rec['rel_diff'] = diff / scale
    if diff > tol:
      rec['flags'].append('start_worse: start value %.17g is worse than stored %s by %.3g, more than the cutoff '
          'tolerance %.3g: the start is not optimal (the cutoff rejects it), or the stored value is better than '
          'the optimum (the cutoff removes the optimum, and runs end with no solution)' % (val, text, diff, tol))
    elif -diff > AGREE_TOL * scale:
      rec['warnings'].append('start_better: start value %.17g is better than stored %s by %.3g (relative); the stored '
          'value is not the optimum, but it is worse than it, so the cutoff keeps the start and BestBdStop never '
          'fires (no effect on the runs)' % (val, text, -diff / scale))
    elif rec.get('rounded'):
      rec['warnings'].append('rounded (%s), but agrees with the start (within the cutoff tolerance one way, 1e-6 '
          'the other): no effect on the runs' % rec['rounded'])
  if (unknown or missing) and not missing_obj:
    rec['notes'].append('start gives %d of %d variables' % (len(cols) - len(missing), len(cols)))
  rec['status'] = 'flag' if rec['flags'] else ('warn' if rec['warnings'] else 'ok')
  return rec


def main():
  vpc = os.path.abspath(os.path.join(HERE, '..', '..'))
  ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
  ap.add_argument('--pairs', default=os.path.join(HERE, 'pairs.csv'))
  ap.add_argument('--ip-obj', default=os.path.join(vpc, 'data', 'ip_obj.csv'))
  ap.add_argument('--rounded-list', default=os.path.join(vpc, 'scripts', 'ip_obj', 'rounded_instances.csv'))
  ap.add_argument('--instance-dir', default=os.path.expanduser('~/instances'))
  ap.add_argument('--solution-dir', default=os.path.expanduser('~/solutions'))
  ap.add_argument('--out', default=None, help='also write the table to this CSV file')
  args = ap.parse_args()

  with open(args.pairs, newline='') as f:
    pairs = list(csv.DictReader(f))
  ip_rows = read_ip_obj(args.ip_obj)
  rounded = read_rounded_list(args.rounded_list)
  recs = [check_pair(pr, ip_rows, rounded, args.instance_dir, args.solution_dir) for pr in pairs]

  for r in recs:
    so = '%.12g' % r['start_obj'] if 'start_obj' in r else '-'
    print('%-5s %-18s d%-3s stored %-16s start %-18s %s' % (r['status'].upper(), r['instance'], r['d'],
        r['stored'] or '-', so, '; '.join(r['errors'] + r['flags'] + r['warnings'] + r['notes'])))
  n = {k: sum(r['status'] == k for r in recs) for k in ('ok', 'warn', 'flag', 'error')}
  print('%d pairs: %d ok, %d with warnings only (no effect on the runs), %d flagged, %d with errors.'
      % (len(recs), n['ok'], n['warn'], n['flag'], n['error']))
  if args.out:
    keys = ['instance', 'd', 'status', 'ip_obj_row', 'stored', 'start_obj', 'rel_diff', 'rounded', 'rounding_rel', 'mst']
    with open(args.out, 'w', newline='') as f:
      w = csv.writer(f)
      w.writerow(keys + ['errors', 'flags', 'warnings', 'notes'])
      for r in recs:
        w.writerow([r.get(k, '') for k in keys] + ['; '.join(r[k]) for k in ('errors', 'flags', 'warnings', 'notes')])
  sys.exit(1 if n['error'] else (3 if n['flag'] else 0))


if __name__ == '__main__':
  main()
