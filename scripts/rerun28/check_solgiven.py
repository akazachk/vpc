#!/usr/bin/env python3
"""
Check, before the solgiven setup runs, the two things it gives Gurobi for each pair: the stored optimum
(data/ip_obj.csv, row <instance>_presolved) and the MIP start (<instance>_presolved_gurobi.mst.gz).
Standard library only. prepare_rerun.sh -S solgiven runs it and stops if it flags anything.

Usage:
  python3 check_solgiven.py [--pairs pairs.csv] [--ip-obj data/ip_obj.csv]
                            [--instance-dir ~/instances] [--solution-dir ~/solutions] [--out file.csv]

What strategy 8728 does with them (src/test/GurobiHelper.cpp, use_best_bound): Gurobi reads the .mst file
as a MIP start, and BestBdStop is set to (stored optimum - 1e-7), so a run stops once its dual bound
reaches the stored value. With an optimal start, Gurobi also stops on its own once the relative gap is
at most MIPGap = 1e-4. So, for a minimization model:
  - a stored value below the optimum by more than about 1e-4 (relative) stops runs before optimality is
    proven, at a bound the stored value allows;
  - a stored value below the optimum by less than that, or above it, changes nothing: the gap stop comes
    first, or BestBdStop never fires;
  - a start that is not optimal brings the primal side back into the runs.
The check computes the objective value of the MIP start on the presolved model (objective row of the MPS
file, with its constant) and compares it with the stored value:
  FLAG  start_worse:  the start's value is worse than the stored value by more than 1e-4 (relative).
        Either the start is not optimal, or the stored value is too good (e.g., rounded down) and runs
        would stop early. Find out which before running.
  FLAG  start_better: the start's value is better than the stored value by more than 1e-6 (relative).
        The stored value is not the optimum. BestBdStop then never fires (harmless for the stop), but
        the stored value is wrong; fix it, or accept that only the gap stop applies.
  FLAG  no_ip_obj, starred (best found, not proven), partial or unreadable start, missing objective
        coefficients for variables the start leaves out.
  note  rounded: the stored value looks rounded (the rules of scripts/ip_obj/build_list.py, or the pair is
        on the #112 list and its value is unchanged) but agrees with the start within 1e-4, so it does not
        change the runs.
  ERROR missing instance or solution file.
Exit status: 0 nothing flagged, 3 flags only (prepare_rerun.sh -F writes the job list anyway), 1 errors.
"""
import argparse
import bz2
import csv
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

GAP_TOL = 1e-4      # Gurobi's default MIPGap (relative)
AGREE_TOL = 1e-6    # relative; differences below this are rounding of the start's values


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
  rec = dict(instance=orig, d=pr['disj_terms'], ip_obj_row=name, flags=[], notes=[], errors=[])
  text = ip_rows.get(name)
  rec['stored'] = text if text is not None else ''
  stored = num(text) if text is not None else None
  if text is None or stored is None:
    rec['flags'].append('no_ip_obj: no usable row %s in ip_obj.csv (BestBdStop is not set)' % name)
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
  if sense < 0:
    rec['notes'].append('maximization model: BestBdStop as set by the code never fires; only the gap stop applies')
  unknown = [v for v in start if v not in cols]
  missing = [c for c in cols if c not in start]
  if unknown:
    rec['flags'].append('start names %d variables that are not in the model (first: %s): wrong .mst file?'
        % (len(unknown), unknown[0]))
  missing_obj = [c for c in missing if coef.get(c, 0.) != 0.]
  if missing:
    rec['notes'].append('start gives %d of %d variables; Gurobi completes the rest' % (len(cols) - len(missing), len(cols)))
  if missing_obj:
    rec['flags'].append('partial start: %d left-out variables have objective coefficients; cannot compute its value'
        % len(missing_obj))
  else:
    val = const + math.fsum(c * start.get(col, 0.) for col, c in coef.items())
    rec['start_obj'] = val
    if stored is not None:
      scale = max(1., abs(stored))
      diff = sense * (val - stored)  # > 0: start worse than the stored value
      rec['rel_diff'] = diff / scale
      if diff > GAP_TOL * scale:
        rec['flags'].append('start_worse: start value %.17g is worse than stored %s by %.3g (relative); '
            'start not optimal, or stored value too good (runs would stop early)' % (val, text, diff / scale))
      elif -diff > AGREE_TOL * scale:
        rec['flags'].append('start_better: start value %.17g is better than stored %s by %.3g (relative); '
            'stored value is not the optimum' % (val, text, -diff / scale))
      elif rec.get('rounded'):
        rec['notes'].append('rounded (%s), but agrees with the start within 1e-4: no effect on the runs' % rec['rounded'])
  rec['status'] = 'flag' if rec['flags'] else 'ok'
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
        r['stored'] or '-', so, '; '.join(r['errors'] + r['flags'] + r['notes'])))
  n_err = sum(r['status'] == 'error' for r in recs)
  n_flag = sum(r['status'] == 'flag' for r in recs)
  print('%d pairs: %d ok, %d flagged, %d with errors.' % (len(recs), len(recs) - n_err - n_flag, n_flag, n_err))
  if args.out:
    keys = ['instance', 'd', 'status', 'ip_obj_row', 'stored', 'start_obj', 'rel_diff', 'rounded', 'mst']
    with open(args.out, 'w', newline='') as f:
      w = csv.writer(f)
      w.writerow(keys + ['errors', 'flags', 'notes'])
      for r in recs:
        w.writerow([r.get(k, '') for k in keys] + ['; '.join(r[k]) for k in ('errors', 'flags', 'notes')])
  sys.exit(1 if n_err else (3 if n_flag else 0))


if __name__ == '__main__':
  main()
