#!/usr/bin/env python3
"""Build scripts/ip_obj/rounded_instances.csv: the rows of data/ip_obj.csv whose stored optimum
looks rounded and could make the use_best_bound cutoff (stored value +/- 1e-7) cut off the true
optimum (issue #112), one line per row, sorted easiest first.

Usage (from the repository root):
  python3 scripts/ip_obj/build_list.py [--vpc-dir .] [--out scripts/ip_obj/rounded_instances.csv]
      [--instance-dir DIR ...] [--missing-out FILE] [--solu FILE | --no-solu] [--include-presolved]

Standard library only. See scripts/ip_obj/README.md for the selection rule and the tiers.

Selection (a row is listed if any reason applies; the reasons are in the "reasons" column):
  dec<=4     non-integer value with 1-4 decimals (the criterion in issue #112)
  dec5-6     non-integer value with 5 or 6 decimals and fewer than 13 significant digits (with 13 or
             more, e.g. nb10tb's 13796452423.08137*, the value is full precision): rounding at the
             last digit can be off by up to
             5e-6 or 5e-7, more than the 1e-7 cutoff tolerance (many of these fill exactly 11
             characters, the width of Excel's "General" format, i.e., they were cut by Excel)
  enotation  value in E notation (e.g., -3.2041E+13): Excel shortened it to 6 significant digits
  wide_int   integer with 10 or more digits: at 11 characters Excel cannot show a fraction, so a
             fractional optimum would have been rounded to an integer (e.g., neos-1225589 stores
             1231065192; Gurobi 10 found 1231065191.85)
  near_int   non-integer within 1e-4 of an integer, with at most 11 digits: a solver's
             tolerance-level output (e.g., noswot stores -41.00000885, Gurobi 10 finds -41);
             full-precision best known values such as n3700's 1218974.9999999998* are not listed
Values with 7 or more decimals are otherwise kept (rounding error at most 5e-8). Integer values,
"?", "Infeasible", "Unbounded", and empty values are not listed. A value with a trailing "*" (a
best known value, not proven optimal) is listed if it meets a rule above, in the last tier.

Only the original models are listed by default (Aleks, PR #117): the presolved models will be
presolved again with Gurobi 14 for the rerun, so their stored values are redone then. With
--include-presolved each _presolved row is listed as its own line too (the saved Gurobi results
show presolved models whose optimum differs from the original's, e.g., ej_presolved,
enlight*_presolved, flugpl_presolved: presolve solves the whole model and the objective constant
is lost; rocI-3-11_presolved: -50303 vs -50403).

MIPLIB 2017's data/miplib2017-v38.solu is read by default (--solu FILE, --no-solu; rule in solu.py).
An original line whose =opt= value has more digits than the stored value and agrees with it within
rounding is dropped only if the stored value is already the weaker cutoff (stored >= .solu + half a
unit in its last digit for a minimization model, <= .solu - that for maximization), with the sense
read from the MPS file (--instance-dir, then data/instances); the line stays when the sense is
unknown. The .solu values are never written to data/ip_obj.csv. The case of every line is in the
solu_case, solu_value and solu_note columns (solu_mismatch: the =opt= value disagrees beyond
rounding).

A line is tiered by the saved no-cut B&B runs of its own model. Where its own model has none, the
runs of the other version (for an original line, the presolved model) are used as a fallback, and
the signal column says so.
"""
import argparse
import csv
import glob
import math
import os
import re
import statistics
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from instance_paths import find_instance, set_folder  # noqa: E402
from solu import DEFAULT_SOLU, classify_solu, mps_sense, parse_solu, source_name, stored_is_weaker  # noqa: E402

ORIG_PREFIX = 'original'
PRES_PREFIX = 'presolved_gurobi'
PRES_SUFFIX = '_presolved'


def read_ip_obj(path):
    with open(path, encoding='utf-8-sig', newline='') as f:
        rows = list(csv.reader(f))
    out = []
    for r in rows[1:]:
        if not r or not r[0]:
            continue
        out.append((r[0], r[1].strip(), r[2] if len(r) > 2 else ''))
    return out


NUM_RE = re.compile(r'^-?(\d+)(?:\.(\d+))?$')
ENOT_RE = re.compile(r'^-?\d+(?:\.\d+)?[eE][-+]?\d+$')


def classify(value):
    """Return (reasons, starred) for a stored value string."""
    starred = value.endswith('*')
    v = value.rstrip('*').strip()
    reasons = []
    if ENOT_RE.match(v):
        reasons.append('enotation')
        return reasons, starred
    m = NUM_RE.match(v)
    if not m:
        return reasons, starred
    int_part, dec_part = m.group(1), m.group(2) or ''
    if dec_part.rstrip('0'):
        if len(dec_part) <= 4:
            reasons.append('dec<=4')
        elif len(dec_part) <= 6 and len((int_part + dec_part).lstrip('0')) < 13:
            reasons.append('dec5-6')  # with 13+ significant digits the value is full precision
        x = float(v)
        if len(int_part.lstrip('0') + dec_part) <= 11 and abs(x - round(x)) <= 1e-4:
            reasons.append('near_int')
    else:
        if len(int_part.lstrip('0')) >= 10:
            reasons.append('wide_int')
    return reasons, starred


def strip_ext(p):
    for ext in ('.mps.gz', '.mps.bz2', '.mps', '.lp.gz', '.lp'):
        if p.endswith(ext):
            return p[:-len(ext)]
    return p


def collect_paths(vpc):
    """Map instance name -> list of (relative path, source) seen in the repository."""
    paths = {}

    def add(rel, src):
        rel = strip_ext(rel.strip().strip('/'))
        if not rel or rel.endswith('/'):
            return
        if not (rel.startswith(ORIG_PREFIX + '/') or rel.startswith(PRES_PREFIX + '/')):
            return
        name = rel.rsplit('/', 1)[-1]
        paths.setdefault(name, [])
        if rel not in [p for p, _ in paths[name]]:
            paths[name].append((rel, src))

    for f in sorted(glob.glob(os.path.join(vpc, 'data', 'batches', '*.instances'))) + \
            sorted(glob.glob(os.path.join(vpc, 'data', 'experiments', '*.test'))):
        with open(f) as fh:
            for line in fh:
                add(line.split(',')[0], os.path.relpath(f, vpc))
    for sub, prefix in (('original', ORIG_PREFIX), ('presolved', PRES_PREFIX)):
        for f in sorted(glob.glob(os.path.join(vpc, 'data', 'batches', sub, '*.batch'))):
            with open(f) as fh:
                for line in fh:
                    line = line.strip()
                    if '/' in line and not line.endswith('/'):
                        add(prefix + '/' + line, os.path.relpath(f, vpc))
    inst_root = os.path.join(vpc, 'data', 'instances')
    for f in sorted(glob.glob(os.path.join(inst_root, '**', '*.mps*'), recursive=True)):
        add(os.path.relpath(f, inst_root), 'data/instances')
    pairs = os.path.join(vpc, 'scripts', 'rerun28', 'pairs.csv')
    if os.path.exists(pairs):
        with open(pairs, newline='') as fh:
            for r in csv.DictReader(fh):
                add(r['path'], 'scripts/rerun28/pairs.csv')
    for f in sorted(glob.glob(os.path.join(vpc, 'results', 'saved', 'vpc-*.csv'))):
        rows = read_saved(f)
        if rows is None:
            continue
        hdr, data = rows
        if 'filename' not in hdr:
            continue
        i = hdr['filename']
        for r in data:
            fn = r[i] if i < len(r) else ''
            k = fn.find('/instances/')
            if k >= 0:
                add(fn[k + len('/instances/'):], os.path.relpath(f, vpc) + ' (filename)')
    return paths


def read_saved(f):
    with open(f, newline='') as fh:
        rows = list(csv.reader(fh))
    if len(rows) < 3:
        return None
    hdr = {}
    for i, k in enumerate(rows[1]):
        hdr.setdefault(k, i)  # first occurrence (some names repeat)
    return hdr, rows[2:]


def fnum(s):
    try:
        x = float(s)
        return x if math.isfinite(x) else None
    except (TypeError, ValueError):
        return None


def rel_gap(obj, bound):
    if obj is None or bound is None:
        return math.inf
    return abs(obj - bound) / max(1e-10, abs(obj))


class Evidence:
    """Saved no-cut B&B runs (time, solved, obj, bound) and sizes for one model."""

    def __init__(self):
        self.runs = []  # (time, timelimit, solved, obj, bound, source)
        self.size = None  # (rows, cols, nnz, source)


def collect_evidence(vpc):
    ev = {}

    def get(name):
        return ev.setdefault(name, Evidence())

    # vpc-preprocess: Gurobi 10.0.2, presolve off, 1 thread, 1 run, MIPGap 1e-4, time limit 7200 s,
    # on the original model (ORIG) and on the presolved model written by vpc (CLEANED)
    f = os.path.join(vpc, 'results', 'saved', 'vpc-preprocess.csv')
    if os.path.exists(f):
        hdr, data = read_saved(f)
        for r in data:
            name = r[hdr['INSTANCE']]
            for tag, model in (('ORIG', name), ('CLEANED', name + PRES_SUFFIX)):
                t = fnum(r[hdr[tag + ' BEST GUR TIME']])
                o = fnum(r[hdr[tag + ' BEST GUR OBJ']])
                b = fnum(r[hdr[tag + ' BEST GUR BOUND']])
                if t is not None:
                    solved = t < 7200 - 1 and rel_gap(o, b) <= 1.01e-4
                    get(model).runs.append((t, 7200, solved, o, b, 'grb10.0.2:preprocess'))
                rows_, cols_, dens = (fnum(r[hdr[tag + ' ROWS']]), fnum(r[hdr[tag + ' COLS']]),
                                      fnum(r[hdr[tag + ' A-DENSITY']]))
                if rows_ and cols_ and get(model).size is None:
                    nnz = round(rows_ * cols_ * dens) if dens is not None else None
                    get(model).size = (int(rows_), int(cols_), nnz, 'vpc-preprocess.csv')
    # bb0bb, bb0, rounds, sparse, disjset: Gurobi 10.0.3; bb: Gurobi 10.0.1; all presolve off,
    # 1 thread, MIPGap 1e-4, time limit 3600 s, on the presolved models; no-cut arm (REF) only
    for base in ('vpc-bb0bb', 'vpc-bb0', 'vpc-rounds', 'vpc-sparse', 'vpc-disjset', 'vpc-bb'):
        f = os.path.join(vpc, 'results', 'saved', base + '.csv')
        if not os.path.exists(f):
            continue
        hdr, data = read_saved(f)
        for r in data:
            if 'ALL REF TIME' not in hdr or hdr['ALL REF TIME'] >= len(r):
                continue
            name = r[hdr['INSTANCE']]
            ver = r[hdr['gurobi_version']] if 'gurobi_version' in hdr else ''
            tl = fnum(r[hdr['bb_timelimit']]) or 3600
            ts = r[hdr['ALL REF TIME']].split(';')
            os_ = r[hdr['ALL REF OBJ']].split(';')
            bs = r[hdr['ALL REF BOUND']].split(';')
            for t, o, b in zip(ts, os_, bs):
                t, o, b = fnum(t), fnum(o), fnum(b)
                if t is None:
                    continue
                solved = t < tl - 1 and rel_gap(o, b) <= 1.01e-4
                get(name).runs.append((t, tl, solved, o, b, 'grb%s:%s' % (ver, base[4:])))
            if get(name).size is None and 'ROWS' in hdr:
                rows_, cols_ = fnum(r[hdr['ROWS']]), fnum(r[hdr['COLS']])
                dens = fnum(r[hdr['A-DENSITY']]) if 'A-DENSITY' in hdr else None
                if rows_ and cols_:
                    nnz = round(rows_ * cols_ * dens) if dens is not None else None
                    get(name).size = (int(rows_), int(cols_), nnz, base + '.csv')
    return ev


def summarize(evd):
    """Median time over saved runs, whether the median run solved, and the signal label."""
    if not evd or not evd.runs:
        return None
    runs = sorted(evd.runs, key=lambda x: (x[0] if x[2] else math.inf))
    med = runs[(len(runs) - 1) // 2]  # lower median; an unsolved run sorts as +inf
    sources = sorted(set(r[5] for r in evd.runs))
    if med[2]:
        return ('time', med[0], len(evd.runs), sources)
    # unsolved: report the smallest final gap among the runs
    gaps = [rel_gap(r[3], r[4]) for r in evd.runs]
    return ('unsolved', min(gaps), len(evd.runs), sources)


def proven_obj(evd):
    """A saved objective value whose saved bound equals it (gap ~0), if any, with its source."""
    if not evd:
        return None
    for t, tl, solved, o, b, src in evd.runs:
        if o is not None and b is not None and abs(o - b) <= 1e-9 * max(1.0, abs(o)):
            return (o, src)
    return None


TIERS = [
    ('T1', 'saved time < 10 s'),
    ('T2', 'saved time 10-60 s'),
    ('T3', 'saved time 60-600 s'),
    ('T4', 'saved time >= 600 s'),
    ('T5', 'no saved time; by size (needs --instance-dir)'),
    ('T6', 'no signal'),
    ('T7', 'unsolved in saved runs (hit 3600/7200 s)'),
    ('T8', 'best known only (*), not proven optimal'),
]


def open_mps(path):
    if path.endswith('.gz'):
        import gzip
        return gzip.open(path, 'rt', errors='replace')
    if path.endswith('.bz2'):
        import bz2
        return bz2.open(path, 'rt', errors='replace')
    return open(path, errors='replace')


def mps_size(path):
    """(rows, cols, nonzeros) of an MPS file, without the objective row; None if unreadable."""
    rows, cols, nnz = 0, 0, 0
    obj, section, last_col, integer_marker = None, None, None, False
    try:
        with open_mps(path) as f:
            for line in f:
                if not line.strip() or line[0] == '*':
                    continue
                if not line[0].isspace():
                    section = line.split()[0].upper()
                    if section in ('RHS', 'RANGES', 'BOUNDS', 'ENDATA', 'SOS', 'QUADOBJ',
                                   'QSECTION', 'QCMATRIX', 'INDICATORS'):
                        if section == 'ENDATA':
                            break
                    continue
                tok = line.split()
                if section == 'ROWS':
                    if tok[0].upper() == 'N':
                        if obj is None:
                            obj = tok[1]
                    else:
                        rows += 1
                elif section == 'COLUMNS':
                    if len(tok) >= 3 and tok[1].strip("'").upper() == 'MARKER':
                        continue
                    if tok[0] != last_col:
                        cols += 1
                        last_col = tok[0]
                    for k in range(1, len(tok) - 1, 2):
                        if tok[k] != obj:
                            nnz += 1
    except (OSError, EOFError, ValueError):
        return None
    return rows, cols, nnz


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('--vpc-dir', default=os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..'))
    ap.add_argument('--out', default=None, help='default: <vpc-dir>/scripts/ip_obj/rounded_instances.csv')
    ap.add_argument('--instance-dir', action='append', default=[],
                    help='optional, repeatable: root of an instance tree (e.g. ~/instances), searched in '
                         'order. Each path is then checked on disk (path_status gets found, '
                         'found:<layout>, or missing; see instance_paths.py) and lines with no saved '
                         'time are sorted by the nonzeros read from their MPS file')
    ap.add_argument('--include-presolved', action='store_true',
                    help='also list the _presolved rows (default: original models only)')
    ap.add_argument('--solu', default=os.path.normpath(DEFAULT_SOLU),
                    help='MIPLIB .solu file: drop the lines whose =opt= value has more digits than the '
                         'stored value and agrees with it within rounding, when the stored value is already '
                         'the weaker cutoff (sense from the MPS file; kept if unknown); its values are never '
                         'written; see solu.py (default: %(default)s)')
    ap.add_argument('--no-solu', action='store_true', help='do not use a .solu file')
    ap.add_argument('--verbose-solu', action='store_true', help='print every line dropped because of the .solu file')
    ap.add_argument('--missing-out', default=None,
                    help='with --instance-dir: write the missing lines (instance, path, set folder) here')
    args = ap.parse_args()
    vpc = os.path.abspath(args.vpc_dir)
    out = args.out or os.path.join(vpc, 'scripts', 'ip_obj', 'rounded_instances.csv')

    roots = [os.path.abspath(os.path.expanduser(d)) for d in args.instance_dir]
    ip = read_ip_obj(os.path.join(vpc, 'data', 'ip_obj.csv'))
    paths = collect_paths(vpc)
    ev = collect_evidence(vpc)
    if args.no_solu or (args.solu == os.path.normpath(DEFAULT_SOLU) and not os.path.exists(args.solu)):
        args.solu = ''
    solu = parse_solu(args.solu) if args.solu else {}
    solu_src = source_name(args.solu) if args.solu else ''
    solu_cases, solu_dropped = {}, []
    # MPS files to read the objective sense from (for the .solu rule): --instance-dir, then data/instances
    sense_roots = roots + [os.path.join(vpc, 'data', 'instances')]

    lines = []
    n_pres_skipped = 0
    for name, value, set_ in ip:
        reasons, starred = classify(value)
        if not reasons:
            continue
        presolved = name.endswith(PRES_SUFFIX)
        if presolved and not args.include_presolved:
            n_pres_skipped += 1
            continue
        base = name[:-len(PRES_SUFFIX)] if presolved else name
        prefix = PRES_PREFIX if presolved else ORIG_PREFIX
        cands = [p for p, _ in paths.get(name, []) if p.startswith(prefix + '/')]
        if cands:
            # prefer the directory that matches the SET column
            cands.sort(key=lambda p: (p.split('/')[1] != set_, p))
            path, path_status = cands[0], 'verified'
        else:
            path, path_status = '%s/%s/%s' % (prefix, set_, name), 'derived'
        f = None
        if roots:
            f, root, kind, note = find_instance(roots, path)
            if f is None:
                path_status += ',missing'
            elif kind == 'exact':
                path_status += ',found'
            else:
                path_status += ',found:' + kind
        s_case, s_val, s_note = classify_solu(name, value, solu) if solu else ('', '', '')
        key = s_case or 'no entry'
        if s_case == 'solu_opt':
            # drop only if the stored value is already the weaker cutoff (needs the sense, from the MPS file)
            sf = f or find_instance(sense_roots, path)[0]
            sense = mps_sense(sf) if sf else None
            if sense is None:
                key, s_note = 'solu_opt/unknown', 'more digits; kept: objective sense unknown (no MPS file)'
            elif stored_is_weaker(value, s_val, sense):
                solu_cases['solu_opt/dropped'] = solu_cases.get('solu_opt/dropped', 0) + 1
                solu_dropped.append((name, value, s_val, sense))
                continue
            else:
                key, s_note = 'solu_opt/changes', ('more digits; kept: the stored value is not the weaker '
                                                   'cutoff (%s)' % ('max' if sense == -1 else 'min'))
        if solu:
            solu_cases[key] = solu_cases.get(key, 0) + 1
        # difficulty: the same model first, then the other version of the instance as a proxy
        other = base if presolved else base + PRES_SUFFIX
        s = summarize(ev.get(name))
        proxy = False
        if s is None:
            s = summarize(ev.get(other))
            proxy = s is not None
        size = (ev.get(name).size if name in ev else None) or (ev.get(other).size if other in ev else None)
        if s is not None and s[0] == 'time':
            t = s[1]
            tier = 'T1' if t < 10 else 'T2' if t < 60 else 'T3' if t < 600 else 'T4'
            signal = 'median no-cut B&B time (s) over %d saved runs [%s]%s' % (
                s[2], ', '.join(s[3]), ' (fallback: runs of the %s model; none saved for this model)' % ('original' if presolved else 'presolved') if proxy else '')
            sval, key = '%.3f' % t, t
        elif s is not None:
            tier = 'T7'
            signal = 'smallest final gap over %d saved runs, all at the time limit [%s]%s' % (
                s[2], ', '.join(s[3]), ' (fallback: runs of the %s model; none saved for this model)' % ('original' if presolved else 'presolved') if proxy else '')
            sval, key = ('%.3g' % s[1]) if math.isfinite(s[1]) else 'inf', s[1]
        else:
            if size is None and f is not None:
                sz = mps_size(f)
                if sz is not None:
                    size = (sz[0], sz[1], sz[2], 'the MPS file')
            if size is not None:
                tier = 'T5'
                nnz = size[2] if size[2] is not None else size[0] * size[1]
                signal = 'nonzeros from %s' % size[3]
                sval, key = str(nnz), nnz
            else:
                tier, signal, sval, key = 'T6', 'none', '', 0
        po = proven_obj(ev.get(name))
        lines.append({
            'instance': name,
            'path': path,
            'path_status': path_status,
            'stored_value': value,
            'set': set_,
            'reasons': ';'.join(reasons) + (';best_known' if starred else ''),
            'tier': ('T8' if starred else tier),
            'signal': signal,
            'signal_value': sval,
            'rows': size[0] if size else '',
            'cols': size[1] if size else '',
            'saved_grb10_obj': repr(po[0]) if po else '',
            'saved_grb10_obj_source': po[1] if po else '',
            'solu_case': s_case,
            'solu_value': s_val,
            'solu_note': ('%s: %s' % (solu_src, s_note)) if s_note else (solu_src if s_case else ''),
            '_key': (starred, tier, key, name),
        })
    lines.sort(key=lambda d: d['_key'])
    cols = ['line', 'instance', 'path', 'path_status', 'stored_value', 'set', 'reasons', 'tier',
            'signal', 'signal_value', 'rows', 'cols', 'saved_grb10_obj', 'saved_grb10_obj_source',
            'solu_case', 'solu_value', 'solu_note']
    with open(out, 'w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=cols, extrasaction='ignore', lineterminator='\n')
        w.writeheader()
        for i, d in enumerate(lines, 1):
            d['line'] = i
            w.writerow(d)

    # summary
    from collections import Counter
    print('Wrote %d lines to %s' % (len(lines), out))
    if n_pres_skipped:
        print('(%d _presolved rows with a rounded value not listed; --include-presolved lists them)' % n_pres_skipped)
    print('signal from the other version of the model (fallback): %d' % sum('(fallback' in d['signal'] for d in lines))
    print('paths: %s' % dict(sorted(Counter(d['path_status'] for d in lines).items())))
    if roots:
        miss = [d for d in lines if d['path_status'].endswith(',missing')]
        found = len(lines) - len(miss)
        print('on disk (%s): found %d, missing %d' % (', '.join(roots), found, len(miss)))
        for k, n in sorted(Counter(set_folder(d['path']) for d in miss).items()):
            print('  missing in %-32s %d' % (k, n))
        if args.missing_out:
            with open(args.missing_out, 'w', newline='') as fh:
                w = csv.writer(fh, lineterminator='\n')
                w.writerow(['instance', 'path', 'set_folder'])
                for d in miss:
                    w.writerow([d['instance'], d['path'], set_folder(d['path'])])
            print('missing lines written to %s' % args.missing_out)
    if solu:
        print('%s: %d entries; selected original lines by case:' % (solu_src, len(solu)))
        rows_ = [('solu_opt/dropped', 'more digits, agrees within rounding, stored is the weaker cutoff (sense from the MPS file): dropped'),
                 ('solu_opt/unknown', 'more digits, agrees within rounding, sense unknown (no MPS file): kept'),
                 ('solu_opt/changes', 'more digits, agrees within rounding, .solu is the weaker cutoff: kept'),
                 ('solu_same', 'agrees, no extra digits: kept'),
                 ('solu_mismatch', 'disagrees beyond rounding: kept'),
                 ('solu_best', 'best known only: kept'), ('solu_inf', 'infeasible: kept'),
                 ('solu_unbd', 'unbounded: kept'), ('solu_unkn', 'unknown: kept'), ('no entry', 'no entry: kept')]
        for k, what in rows_:
            print('  %-17s %4d  %s' % (k, solu_cases.get(k, 0), what))
        for k in sorted(set(solu_cases) - set(k for k, _ in rows_)):
            print('  %-17s %4d' % (k, solu_cases[k]))
        if args.verbose_solu:
            for n, a, b, sense in solu_dropped:
                print('    dropped %-36s stored %s, solu %s, %s' % (n, a, b, 'max' if sense == -1 else 'min'))
        for d in lines:
            if d['solu_case'] == 'solu_mismatch':
                print('    mismatch %-35s stored %s, solu %s' % (d['instance'], d['stored_value'], d['solu_value']))
    print('reasons: %s' % dict(Counter(r for d in lines for r in d['reasons'].split(';'))))
    tiers = Counter(d['tier'] for d in lines)
    print('lines per tier (on the list):')
    for t, desc in TIERS:
        print('  %s %-46s %d' % (t, desc, tiers.get(t, 0)))
    print('  T8 by inner tier: %s' % dict(Counter(d['_key'][1] for d in lines if d['tier'] == 'T8')))
    timed = [float(d['signal_value']) for d in lines if d['tier'] in ('T1', 'T2', 'T3', 'T4')]
    print('saved time < 60 s: %d; < 600 s: %d (of %d lines with a saved time)' % (
        sum(t < 60 for t in timed), sum(t < 600 for t in timed), len(timed)))


if __name__ == '__main__':
    main()
