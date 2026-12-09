#!/usr/bin/env python3
"""Write the optima proven by solve_optima.py into data/ip_obj.csv (issue #112).
Standard library only. See scripts/ip_obj/README.md.

Usage (from the repository root):
  python3 scripts/ip_obj/merge_optima.py SOLVES.csv [SOLVES2.csv ...] [--ip-obj data/ip_obj.csv]
      [--list scripts/ip_obj/rounded_instances.csv] [--dry-run] [--accept-flagged NAME,...]
      [--out FILE]

A row of data/ip_obj.csv is updated only from a solve of that same instance (a _presolved row only
from a solve of the presolved model) with status OPTIMAL and |objective - best_bound| <= 1e-9 *
max(1, |objective|), and not read from a gurobi_cl log (which prints only about 13 digits). The new value is written with repr() (the shortest text that reads back as
the same double), or as an integer when the value is integral, and a trailing "*" on the stored
value is kept. Every other byte of the file is kept: the UTF-8 BOM, the CRLF line endings, the row
order, the SET column, and the text of every row that is not updated.

A row is flagged and not written when the new value disagrees with the stored one beyond rounding:
rounding the new value to the stored value's last digit (for E notation, its last significant
digit) must give the stored value, allowing one unit in that place. Flagged rows can be written
anyway with --accept-flagged NAME,... after a look at them. Rows whose solves disagree with each
other (more than 1e-9 relative) are flagged too.
"""
import argparse
import csv
import math
import os
import sys
import tempfile
import shutil
from decimal import Decimal, InvalidOperation, ROUND_HALF_EVEN, localcontext

BOM = b'\xef\xbb\xbf'
REL_TOL = 1e-9


def fnum(s):
    try:
        x = float(s)
        return x if math.isfinite(x) else None
    except (TypeError, ValueError):
        return None


def proven(row):
    """(value, why_not): value if the row proves an optimum, else None and a reason."""
    st = (row.get('status') or '').strip()
    obj, bd = fnum(row.get('objective')), fnum(row.get('best_bound'))
    if st != 'OPTIMAL':
        return None, 'status %s' % (st or '?')
    if obj is None or bd is None:
        return None, 'OPTIMAL but objective or bound missing'
    if abs(obj - bd) > REL_TOL * max(1.0, abs(obj)):
        return None, 'OPTIMAL but gap %.3g' % (abs(obj - bd) / max(1.0, abs(obj)))
    if 'values from the log' in (row.get('note') or ''):
        return None, 'OPTIMAL but read from the gurobi_cl log (about 13 digits only)'
    return obj, ''


def format_value(v):
    if v == int(v) and abs(v) < 2 ** 53:
        return str(int(v))
    return repr(v)


def consistent_with_stored(new, stored):
    """True if rounding new to the stored value's last digit gives the stored value +/- 1 unit."""
    s = stored.rstrip('*').strip()
    try:
        d = Decimal(s)
    except InvalidOperation:
        return False
    if not d.is_finite():
        return False
    exp = d.as_tuple().exponent  # e.g. -3 for 2666.699, 9 for -3.2041E+13
    with localcontext() as ctx:
        ctx.prec = 80
        unit = Decimal(1).scaleb(exp)
        try:
            rounded = Decimal(repr(new)).quantize(unit, rounding=ROUND_HALF_EVEN)
        except InvalidOperation:
            return False
        return abs(rounded - d) <= unit


def split_line(line):
    """bytes line -> (name, value, rest_without_eol, eol)."""
    body = line.rstrip(b'\r\n')
    eol = line[len(body):]
    parts = body.split(b',', 2)
    while len(parts) < 3:
        parts.append(None)
    return parts[0], parts[1], parts[2], eol


def main():
    here = os.path.dirname(os.path.abspath(__file__))
    vpc = os.path.abspath(os.path.join(here, '..', '..'))
    ap = argparse.ArgumentParser(description='Merge proven optima into data/ip_obj.csv (issue #112).')
    ap.add_argument('solves', nargs='+', help='CSV file(s) written by solve_optima.py')
    ap.add_argument('--ip-obj', default=os.path.join(vpc, 'data', 'ip_obj.csv'))
    ap.add_argument('--list', default=os.path.join(here, 'rounded_instances.csv'),
                    help='the list that was solved, to report lines with no solve (default: %(default)s)')
    ap.add_argument('--out', default=None, help='write here instead of overwriting --ip-obj')
    ap.add_argument('--dry-run', action='store_true', help='report only; write nothing')
    ap.add_argument('--accept-flagged', default='', help='comma-separated names to write even if flagged')
    ap.add_argument('--verbose', '-v', action='store_true', help='print every updated row')
    args = ap.parse_args()
    accept = set(s.strip() for s in args.accept_flagged.split(',') if s.strip())

    # solves: all rows per instance
    solves = {}
    for f in args.solves:
        with open(f, newline='') as fh:
            for r in csv.DictReader(fh):
                if r.get('instance'):
                    solves.setdefault(r['instance'], []).append(r)

    with open(args.ip_obj, 'rb') as fh:
        data = fh.read()
    has_bom = data.startswith(BOM)
    lines = (data[len(BOM):] if has_bom else data).splitlines(keepends=True)

    names_in_file = {}
    for i, line in enumerate(lines[1:], 1):
        name = split_line(line)[0]
        if name:
            names_in_file.setdefault(name.decode('utf-8'), i)

    updated, unchanged, flagged, not_proven, conflicts = [], [], [], [], []
    new_lines = list(lines)
    for name, rows in sorted(solves.items(), key=lambda kv: names_in_file.get(kv[0], 1 << 30)):
        if name not in names_in_file:
            continue
        good, reasons = [], []
        for r in rows:
            v, why = proven(r)
            (good.append(v) if v is not None else reasons.append(why))
        if not good:
            not_proven.append((name, reasons[-1]))
            continue
        if max(good) - min(good) > REL_TOL * max(1.0, abs(good[0])):
            conflicts.append((name, good))
            stored = split_line(lines[names_in_file[name]])[1].decode('utf-8')
            flagged.append((name, stored, 'solves disagree: %s' % ' '.join('%.17g' % g for g in good)))
            continue
        new = good[-1]
        i = names_in_file[name]
        nm, val, rest, eol = split_line(lines[i])
        stored = val.decode('utf-8')
        star = '*' if stored.rstrip().endswith('*') else ''
        text = format_value(new) + star
        if text == stored:
            unchanged.append(name)
            continue
        if not consistent_with_stored(new, stored) and name not in accept:
            flagged.append((name, stored, '%.17g' % new))
            continue
        new_lines[i] = nm + b',' + text.encode('utf-8') + (b',' + rest if rest is not None else b'') + eol
        updated.append((name, stored, text))

    listed = []
    if args.list and os.path.exists(args.list):
        with open(args.list, newline='') as fh:
            listed = [r['instance'] for r in csv.DictReader(fh) if r.get('instance')]
    missing = [n for n in listed if n not in solves]
    unknown = sorted(n for n in solves if n not in names_in_file)

    print('Updated:        %d' % len(updated))
    if args.verbose:
        for n, a, b in updated:
            print('    %-40s %s -> %s' % (n, a, b))
    print('Already exact:  %d (new value has the same text)' % len(unchanged))
    print('Flagged:        %d (not written; new value disagrees with the stored one beyond rounding)' % len(flagged))
    for n, a, b in flagged:
        print('    %-40s stored %s, solved %s' % (n, a, b))
    print('Not proven:     %d (no OPTIMAL row with gap <= %g)' % (len(not_proven), REL_TOL))
    if args.verbose:
        for n, why in not_proven:
            print('    %-40s %s' % (n, why))
    print('Missing:        %d (in the list, no solve yet)' % len(missing))
    if unknown:
        print('Unknown:        %d (solved, but not in %s): %s' % (len(unknown), args.ip_obj, ' '.join(unknown)))
    # information only: an original and its presolved model may legitimately differ (see README)
    solved = {}
    for name, rows in solves.items():
        vals = [v for v in (proven(r)[0] for r in rows) if v is not None]
        if vals:
            solved[name] = vals[-1]
    differ = [(n, solved[n], solved[n + '_presolved']) for n in sorted(solved)
              if n + '_presolved' in solved
              and abs(solved[n] - solved[n + '_presolved']) > REL_TOL * max(1.0, abs(solved[n]))]
    if differ:
        print('Note: %d original/presolved pair(s) have different proven optima (each row was handled '
              'from its own solve):' % len(differ))
        for n, a, b in differ:
            print('    %-40s %.17g vs %.17g' % (n, a, b))
    stars = [n for n, a, b in updated if b.endswith('*')]
    if stars:
        print('Note: %d updated row(s) kept their "*" (best known, not proven) although the solve proved '
              'optimality: %s' % (len(stars), ' '.join(stars)))

    if args.dry_run:
        print('Dry run: nothing written.')
        return
    out = args.out or args.ip_obj
    if not updated and out == args.ip_obj:
        print('Nothing to write.')
        return
    payload = (BOM if has_bom else b'') + b''.join(new_lines)
    d = os.path.dirname(os.path.abspath(out)) or '.'
    fd, tmp = tempfile.mkstemp(dir=d, prefix='.ip_obj.', suffix='.tmp')
    with os.fdopen(fd, 'wb') as fh:
        fh.write(payload)
    if os.path.exists(out):
        shutil.copymode(out, tmp)
    else:
        os.chmod(tmp, 0o644)
    os.replace(tmp, out)
    print('Wrote %s' % out)


if __name__ == '__main__':
    main()
