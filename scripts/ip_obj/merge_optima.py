#!/usr/bin/env python3
"""Write the optima proven by solve_optima.py into data/ip_obj.csv (issue #112).
Standard library only. See scripts/ip_obj/README.md.

Usage (from the repository root):
  python3 scripts/ip_obj/merge_optima.py SOLVES.csv [SOLVES2.csv ...] [--ip-obj data/ip_obj.csv]
      [--list scripts/ip_obj/rounded_instances.csv] [--dry-run] [--accept-flagged NAME,...]
      [--out FILE] [--solu FILE | --no-solu] [--solu-rule weaker|solu] [--instance-dir DIR ...]

_presolved rows are never written: the presolved models will be presolved again with Gurobi 14
for the rerun, so their values are redone then; the report lists them as "not re-solved". Any other
row of data/ip_obj.csv is updated only from a solve of that same instance with status OPTIMAL and |objective - best_bound| <= 1e-9 *
max(1, |objective|), and not read from a gurobi_cl log (which prints only about 13 digits). The new value is written with repr() (the shortest text that reads back as
the same double), or as an integer when the value is integral, and a trailing "*" on the stored
value is kept. Every other byte of the file is kept: the UTF-8 BOM, the CRLF line endings, the row
order, the SET column, and the text of every row that is not updated.

A proven row is flagged and not written (and the summary says why) when:
  1. it comes from the first version of solve_optima.py, which did not record violations,
     tolerances and the file used (columns max_vio, params, file_variant, model_sense missing);
  2. the solved file is not the listed variant (an original row solved from a file that is, by its
     name or folders, a presolved model; see instance_paths.py);
  3. the solution's largest violation (MaxVio) is missing or above 1e-9;
  4. the new value disagrees with the stored one beyond rounding: rounding the new value to the
     stored value's last digit (for E notation, its last significant digit) must give the stored
     value, allowing one unit in that place (near-integer values such as noswot's -41.00000885 are
     therefore always flagged);
  5. the new value would tighten the cutoff (below the stored value for a minimization model, above
     it for a maximization model, any change if the sense is unknown) and the solve did not use
     IntFeasTol <= 1e-9 and FeasibilityTol <= 1e-9 (solve_optima.py's defaults). A tolerance-level
     solution can sit just below the exact optimum (e.g., 46.74999866786624 for 46.75), and the
     1e-7 cutoff would then cut off the exact optimum; a looser value is harmless.
A new value within 1e-12 (relative) of the stored one is not written (float noise such as
788.263 -> 788.2629999999999). Rows whose proven values disagree with each other (more than 1e-9
relative) are flagged. --accept-flagged NAME,... writes named flagged rows anyway, after a look.

The .solu file (default data/miplib2017-v38.solu; --solu FILE, --no-solu) settles the rows that
solu.py classifies as solu_opt: an =opt= value with more digits than the stored value and agreeing
with it within rounding (rule 4), for the original rows that build_list.py selects (the same rule,
from solu.py, drops them from the solve list). --solu-rule weaker (the default) writes the value
that is weaker as a cutoff, the larger of the stored and the .solu value for a minimization model
and the smaller for a maximization model, with the sense read from the MPS file found under
--instance-dir (default ~/instances and data/instances; minimization is assumed, and reported, if
no file is found); --solu-rule solu writes the .solu value. The report lists each such row with
both values, the sense and the result. A proven solve of the
same row takes precedence, and is flagged if it differs from the solu value by more than
max(1e-7, 1e-12 * |value|) (the cutoff tolerance, or float noise for large values). solu values are never used for _presolved rows. Rows whose =opt= value disagrees
beyond rounding (solu_mismatch) are listed for information and not written.
"""
import argparse
import csv
import math
import os
import sys
import tempfile
import shutil

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from solu import (DEFAULT_SOLU, RULES, classify_solu, consistent_with_stored, mps_sense,  # noqa: E402
                  parse_solu, source_name, weaker_value)
from instance_paths import find_instance  # noqa: E402

BOM = b'\xef\xbb\xbf'
REL_TOL = 1e-9     # proven: |objective - bound| <= REL_TOL * max(1, |objective|)
NOOP_REL = 1e-12   # new value within this (relative) of the stored one: leave the row as it is
VIO_TOL = 1e-9     # largest violation accepted (MaxVio)
TIGHT_TOL = 1e-9   # IntFeasTol and FeasibilityTol at most this count as tight
SOLU_ABS = 1e-7    # a solve and a .solu =opt= value disagree if they differ by more than this
                   # (the cutoff tolerance), or by more than NOOP_REL relative for large values
PRES_SUFFIX = '_presolved'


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


def parse_params(text):
    out = {}
    for part in (text or '').split(';'):
        if '=' in part:
            k, v = part.split('=', 1)
            out[k.strip().lower()] = v.strip()
    return out


def tight_tolerances(row):
    """True if the solve used IntFeasTol <= 1e-9 and FeasibilityTol <= 1e-9."""
    p = parse_params(row.get('params'))
    for key in ('intfeastol', 'feasibilitytol'):
        x = fnum(p.get(key))
        if x is None or x > TIGHT_TOL:
            return False
    return True


def tightens(new, stored_num, sense):
    """True if new would make the cutoff tighter than the stored value does."""
    if stored_num is None:
        return True
    if sense == 1:
        return new < stored_num
    if sense == -1:
        return new > stored_num
    return new != stored_num  # sense unknown: any change counts


def listed_variant(name):
    return 'presolved' if name.endswith('_presolved') else 'original'


def is_new_format(row):
    return all(row.get(c) for c in ('params', 'file_variant', 'model_sense'))


def check_row(name, new, stored, stored_num, row):
    """Reason to flag a proven row instead of writing it, or '' to write it."""
    if not is_new_format(row):
        return 'older solve_optima.py output (no violations, tolerances or file variant recorded); solve again'
    variant = row.get('file_variant') or ''
    if variant != listed_variant(name):
        return 'solved file %s is the %s variant, not the listed %s one' % (
            row.get('file') or '?', variant or 'unknown', listed_variant(name))
    vio = fnum(row.get('max_vio'))
    if vio is None:
        return 'no violation recorded'
    if vio > VIO_TOL:
        return 'solution violates constraints, bounds or integrality by %.3g (> %g)' % (vio, VIO_TOL)
    if not consistent_with_stored(new, stored):
        return 'disagrees with the stored value beyond rounding'
    try:
        sense = int(float(row.get('model_sense')))
    except (TypeError, ValueError):
        sense = 0
    if tightens(new, stored_num, sense) and not tight_tolerances(row):
        return 'would tighten the cutoff, but IntFeasTol/FeasibilityTol were not <= %g (%s)' % (
            TIGHT_TOL, row.get('params') or 'no params recorded')
    return ''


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
    ap.add_argument('solves', nargs='*', help='CSV file(s) written by solve_optima.py')
    ap.add_argument('--solu', default=os.path.normpath(DEFAULT_SOLU),
                    help='MIPLIB .solu file: also write its =opt= values that have more digits than the '
                         'stored value and agree with it within rounding (the lines build_list.py drops '
                         'from the solve list) (default: %(default)s)')
    ap.add_argument('--no-solu', action='store_true', help='do not use a .solu file')
    ap.add_argument('--solu-rule', choices=RULES, default='weaker',
                    help='for those lines, write the value that is weaker as a cutoff (weaker: the larger '
                         'of stored and .solu for a minimization model, the smaller for maximization) or '
                         'the .solu value (solu) (default: %(default)s)')
    ap.add_argument('--instance-dir', action='append', default=[],
                    help='where to find the MPS files, to read the objective sense for --solu-rule weaker '
                         '(repeatable; default: ~/instances and data/instances)')
    ap.add_argument('--ip-obj', default=os.path.join(vpc, 'data', 'ip_obj.csv'))
    ap.add_argument('--list', default=os.path.join(here, 'rounded_instances.csv'),
                    help='the list that was solved, to report lines with no solve (default: %(default)s)')
    ap.add_argument('--out', default=None, help='write here instead of overwriting --ip-obj')
    ap.add_argument('--dry-run', action='store_true', help='report only; write nothing')
    ap.add_argument('--accept-flagged', default='', help='comma-separated names to write even if flagged')
    ap.add_argument('--verbose', '-v', action='store_true', help='print every updated row')
    args = ap.parse_args()
    accept = set(s.strip() for s in args.accept_flagged.split(',') if s.strip())
    if args.no_solu or (args.solu == os.path.normpath(DEFAULT_SOLU) and not os.path.exists(args.solu)):
        args.solu = ''
    if not args.solves and not args.solu:
        ap.error('give solve CSV file(s), --solu, or both')
    roots = [os.path.abspath(os.path.expanduser(d)) for d in
             (args.instance_dir or ['~/instances', os.path.join(vpc, 'data', 'instances')])]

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

    # solu: the same selection (build_list.py's rounding rule) and the same rule (solu.py) as build_list.py
    sys.path.insert(0, here)
    from build_list import classify
    solu_opt, solu_mismatch, solu_src = {}, [], ''
    if args.solu:
        solu = parse_solu(args.solu)
        solu_src = source_name(args.solu)
        for name, i in names_in_file.items():
            stored_ = split_line(lines[i])[1].decode('utf-8').strip()
            if name.endswith(PRES_SUFFIX) or not classify(stored_)[0]:
                continue
            set_ = (split_line(lines[i])[2] or b'').decode('utf-8').split(',')[0].strip()
            case, val, _ = classify_solu(name, stored_, solu)
            if case == 'solu_opt':
                solu_opt[name] = (val, set_)
            elif case == 'solu_mismatch':
                solu_mismatch.append((name, stored_, val))

    updated, unchanged, flagged, not_proven, conflicts = [], [], [], [], []
    pres_solved, solved_names, from_solu = [], set(), []
    new_lines = list(lines)
    for name, rows in sorted(solves.items(), key=lambda kv: names_in_file.get(kv[0], 1 << 30)):
        if name not in names_in_file:
            continue
        if name.endswith(PRES_SUFFIX):
            pres_solved.append(name)
            continue
        i = names_in_file[name]
        nm, val, rest, eol = split_line(lines[i])
        stored = val.decode('utf-8')
        good, reasons = [], []
        for r in rows:
            v, why = proven(r)
            (good.append((v, r)) if v is not None else reasons.append(why))
        # rows of the current format supersede rows of the first version (looser tolerances)
        if any(is_new_format(r) for _, r in good):
            good = [(v, r) for v, r in good if is_new_format(r)]
        if not good:
            not_proven.append((name, reasons[-1]))
            continue
        solved_names.add(name)
        vals = [v for v, _ in good]
        if max(vals) - min(vals) > REL_TOL * max(1.0, abs(vals[0])):
            conflicts.append((name, vals))
            flagged.append((name, stored, ' '.join('%.17g' % g for g in vals), 'solves disagree'))
            continue
        new, row = good[-1]
        if name in solu_opt and abs(new - float(solu_opt[name][0])) > max(SOLU_ABS, NOOP_REL * abs(new)):
            flagged.append((name, stored, '%.17g' % new, 'disagrees with %s (=opt= %s)' % (solu_src, solu_opt[name][0])))
            continue
        star = '*' if stored.rstrip().endswith('*') else ''
        text = format_value(new) + star
        stored_num = fnum(stored.rstrip('*'))
        if text == stored or (stored_num is not None and
                              abs(new - stored_num) <= NOOP_REL * max(1.0, abs(stored_num))):
            unchanged.append(name)
            continue
        why = check_row(name, new, stored, stored_num, row)
        if why and name not in accept:
            flagged.append((name, stored, '%.17g' % new, why))
            continue
        new_lines[i] = nm + b',' + text.encode('utf-8') + (b',' + rest if rest is not None else b'') + eol
        updated.append((name, stored, text))

    # solu values for rows with no proven solve
    solu_report, solu_kept = [], []
    for name, (val, set_) in sorted(solu_opt.items(), key=lambda kv: names_in_file[kv[0]]):
        if name in solved_names:
            continue
        i = names_in_file[name]
        nm, sval, rest, eol = split_line(lines[i])
        stored = sval.decode('utf-8')
        stored_num = fnum(stored.rstrip('*'))
        new = float(val)
        sense_note = ''
        if args.solu_rule == 'weaker':
            f = find_instance(roots, 'original/%s/%s' % (set_, name))[0] if set_ else None
            if f is None:
                f = find_instance(roots, 'original/x/%s' % name)[0]
            sense = mps_sense(f) if f else None
            if sense is None:
                sense, sense_note = 1, 'min assumed (no MPS file found)'
            else:
                sense_note = '%s (MPS file)' % ('max' if sense == -1 else 'min')
            if stored_num is not None:
                new = weaker_value(stored_num, new, sense)
        solu_report.append((name, stored, val, sense_note or 'not needed', format_value(new)))
        star = '*' if stored.rstrip().endswith('*') else ''
        text = format_value(new) + star
        if text == stored or (stored_num is not None and
                              abs(new - stored_num) <= NOOP_REL * max(1.0, abs(stored_num))):
            solu_kept.append(name)  # stored value kept (weaker as a cutoff, or the same double)
            continue
        new_lines[i] = nm + b',' + text.encode('utf-8') + (b',' + rest if rest is not None else b'') + eol
        updated.append((name, stored, text))
        from_solu.append(name)

    listed = []
    if args.list and os.path.exists(args.list):
        with open(args.list, newline='') as fh:
            listed = [r['instance'] for r in csv.DictReader(fh) if r.get('instance')]
    missing = [n for n in listed if n not in solves and n not in from_solu]
    unknown = sorted(n for n in solves if n not in names_in_file)

    print('Updated:        %d' % len(updated))
    if args.verbose:
        for n, a, b in updated:
            print('    %-40s %s -> %s' % (n, a, b))
    if args.solu:
        print('    of which from %s: %d (=opt= with more digits, agreeing within rounding; no solve)' % (
            solu_src, len(from_solu)))
    print('Already exact:  %d (same text, or within 1e-12 relative)' % len(unchanged))
    if args.solu:
        print('Kept (solu):    %d (%s =opt= has more digits, but the stored value is kept: %s)' % (
            len(solu_kept), solu_src, 'it is the weaker cutoff' if args.solu_rule == 'weaker' else 'within 1e-12 relative'))
    print('Flagged:        %d (not written; the reason follows each; --accept-flagged NAME writes one after a look)' % len(flagged))
    for n, a, b, why in flagged:
        print('    %-40s stored %s, solved %s: %s' % (n, a, b, why))
    print('Not proven:     %d (no OPTIMAL row with gap <= %g)' % (len(not_proven), REL_TOL))
    if args.verbose:
        for n, why in not_proven:
            print('    %-40s %s' % (n, why))
    print('Missing:        %d (in the list, no solve yet)' % len(missing))
    if solu_report:
        print('%s =opt= values with more digits (rule %s: %s); %d written, %d left as stored:' % (
            solu_src, args.solu_rule,
            'the value weaker as a cutoff, the larger of stored and .solu for min, the smaller for max'
            if args.solu_rule == 'weaker' else 'the .solu value', len(from_solu), len(solu_kept)))
        print('    %-32s %-18s %-22s %-34s %s' % ('instance', 'stored', 'solu', 'sense', 'result'))
        for n, a, b, sn, res in solu_report:
            print('    %-32s %-18s %-22s %-34s %s' % (n, a, b, sn, res + ('' if n in from_solu else ' (unchanged)')))
    if solu_mismatch:
        print('Note: %d row(s) whose %s =opt= value disagrees with the stored value beyond rounding '
              '(information; solve them, they stay on the list):' % (len(solu_mismatch), solu_src))
        for n, a, b in solu_mismatch:
            print('    %-40s stored %s, solu %s' % (n, a, b))
    # _presolved rows whose stored value looks rounded (build_list.py's rule): left as they are
    try:
        pres_rounded = []
        for line in lines[1:]:
            nm_, val_, _, _ = split_line(line)
            n_ = nm_.decode('utf-8')
            if n_.endswith(PRES_SUFFIX) and classify(val_.decode('utf-8').strip())[0]:
                pres_rounded.append(n_)
    except Exception:  # report only
        pres_rounded = []
    print('Not re-solved:  %d _presolved row(s) with a rounded value (presolved; redo after Gurobi 14 '
          'presolve), left untouched%s' % (len(pres_rounded), '' if args.verbose else ' (-v lists them)'))
    if args.verbose:
        for n in pres_rounded:
            print('    %s' % n)
    if pres_solved:
        print('    solves of _presolved models ignored: %s' % ' '.join(pres_solved))
    if unknown:
        print('Unknown:        %d (solved, but not in %s): %s' % (len(unknown), args.ip_obj, ' '.join(unknown)))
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
