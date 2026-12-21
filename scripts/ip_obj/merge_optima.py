#!/usr/bin/env python3
"""Write the optima proven by solve_optima.py into data/ip_obj.csv, and best found values where
they are safe (issue #112, #123).
Standard library only. See scripts/ip_obj/README.md.

Usage (from the repository root):
  python3 scripts/ip_obj/merge_optima.py SOLVES.csv [SOLVES2.csv ...] [--ip-obj data/ip_obj.csv]
      [--list scripts/ip_obj/rounded_instances.csv] [--dry-run] [--accept-flagged NAME,...]
      [--out FILE] [--solu FILE | --no-solu]

_presolved rows are never written: the presolved models will be presolved again with Gurobi 14
for the rerun, so their values are redone then (until then they hold their original row's value,
issue #171); the report lists them as "not re-solved". Any other
row of data/ip_obj.csv is updated from a proven solve of that same instance (status OPTIMAL,
|objective - best_bound| <= 1e-9 * max(1, |objective|), and not read from a gurobi_cl log, which
prints only about 13 digits; an instance proven only by such a log is flagged, solve again, if the
stored value's cutoff may exclude the log's value, whatever its 13th digit), or, if no solve proved
it, from the best solution of its unproven solves (see below). The new value is written with
repr() (the shortest text that reads back as the same double), or as an integer when the value
is integral, and a trailing "*" on the stored value is kept. Every other byte of the file is kept:
the UTF-8 BOM, the CRLF line endings, the row order, the SET column, and the text of every row
that is not updated.

A proven row is flagged and not written (and the summary says why) when:
  1. it comes from the first version of solve_optima.py, which did not record violations,
     tolerances and the file used (columns max_vio, params, file_variant missing);
  2. the solved file is not the listed variant (an original row solved from a file that is, by its
     name or folders, a presolved model; see instance_paths.py);
  3. the solution's violations are missing or too large: the integrality violation (IntVio) must
     be at most 1e-9, and the constraint and bound violations (ConstrVio, BoundVio, and MaxVio,
     which covers all three) at most the FeasibilityTol of that solve (read from its params, 1e-6,
     Gurobi's default, if none is named; never more than 1e-6 and never less than 1e-9), since
     Gurobi treats a solution within FeasibilityTol as feasible (issue #134). The boundary counts as
     within: a violation recorded as 1e-06 passes with FeasibilityTol=1e-6. A row that does not
     record ConstrVio, BoundVio and IntVio needs MaxVio <= 1e-9, as before;
  4. the new value disagrees with the stored one beyond rounding: rounding the new value to the
     stored value's last digit (for E notation, its last significant digit) must give the stored
     value, allowing one unit in that place (near-integer values such as noswot's -41.00000885 are
     therefore always flagged; for a stored "*" value that the new value beats, the flag says it
     beats the best known value);
  5. the new value would tighten the cutoff (below the stored value for a minimization model, above
     it for a maximization model) and the solve did not use IntFeasTol <= 1e-9 (solve_optima.py's
     default). A tolerance-level solution can sit just below the exact optimum (e.g.,
     46.74999866786624 for 46.75), and the 1e-7 cutoff would then cut off the exact optimum; a
     looser value is harmless. FeasibilityTol does not make a solve tight: rules 3 and 10 check the
     solution's violations, and FeasibilityTol=1e-9 gave wrong optima on Gurobi 14.0.0 (issue #131).
  6. the new value tightens the cutoff by any amount but lies within 1e-3 of a unit in the
     stored value's last digit (e.g., 46.74999866786624 for 46.75, or 2984.4999999 for 2984.5),
     even with tight tolerances: with large objective coefficients, violations within 1e-9 can move
     the objective by more than 1e-7, and a tightening of less than 1e-7 leaves almost no slack
     below a round stored value that is more likely the exact optimum.
 10. the new value tightens the cutoff and the solution violates a constraint or bound by more
     than 1e-9 (allowed by rule 3 up to FeasibilityTol; issue #134): a slightly infeasible solution
     can be better than the optimum, so a value that does not tighten the cutoff may rest on it,
     but a tightening waits for a look (can accept; the stored value, weaker, stays until then). A
     tightening within float noise of a stored value that stays is exempt.
A solve that set FeasibilityTol <= 1e-9 proves nothing (issue #131): Gurobi 14.0.0 reported wrong
optima at gap 0 with it (ger50-17-ptp-pop-3t "optimal" at 5531.29, against a clean 5219.444
solution). Such an OPTIMAL row (a gurobi_cl log's included) is set aside (rule 9): if another
solve, or a gurobi_cl log of a solve without that setting, proves the instance, that proof decides;
if not, the instance is flagged (solve again, with FeasibilityTol at its default) and the stored
value stays, even when it equals the solved value. Its solution still counts as a solution, as for
an unproven solve: in the flag, the checks on unproven solves below say what they find (a better
solution, a bound beyond the stored cutoff, a best found value that would otherwise be written);
against another proof, a better solution flags the solves as disagreeing. A row that rules 1-3
rule out is reported with that reason, as before. Rows already in data/ip_obj.csv are never changed
by this: it only decides what a merge writes.
A row whose model sense is unknown, or whose valid solves disagree on the sense, is flagged (solve
again). A new value is not written when its text equals the stored one; when it tightens the cutoff
by at most two units in the last place of a double or 1e-12 (relative), e.g. 788.263 ->
788.2629999999999 for a minimization model; or when it loosens it by at most two units in the last
place or 1e-12 (relative) and the cutoff built from the stored value (stored + 1e-7 for min,
- 1e-7 for max, computed in double) still covers it, e.g. 1051266.38 -> 1051266.3800000027 (issue
#128). Every other loosening is written: from about 1e5 in magnitude, 1e-12 relative exceeds 1e-7, so
the cutoff test decides, and above about 1.07e9, stored + 1e-7 == stored in double, so even one unit
in the last place would cut off the optimum.

With several proven solves of one row (choose_solve()): current-format rows supersede first-version
rows, rows that pass rules 1-3 supersede the rest, and among those the solves with tight tolerances
decide; the weakest cutoff among them is written (with no tight solve, the weakest valid one).
Flagged (can be accepted): tight solves that disagree with each other by more than min(1e-7, 1e-9 *
max(1, |v|)) (never below float noise), and any other solve (loose, first-version, with no max_vio,
or an OPTIMAL value read from a gurobi_cl log, if weaker whatever its 13th digit; unless the wrong variant
or a violation beyond rule 3 rules it out) that proves a weaker value than the one written, or a value
that the cutoff of the value that stays (stored or written, +/- 1e-7 in double) would exclude, since
loose tolerances can make a value too strong but not too weak. Whenever a row is flagged, the report
also says if the stored value, which then stays, has a cutoff that excludes a proven value (with the
model sense unknown, one more than 1e-7 away). An instance proven only in a gurobi_cl log is flagged
(solve again) if the stored cutoff may exclude the log's value, whatever its 13th digit: from 1e6
in magnitude up, 13 digits cannot certify a 1e-7 cutoff. A stored value whose cutoff excludes a
proof is never kept as float noise, so accepting a flag on it writes the solved value.

Instances that no solve proved (time limit and so on) may still be refined from the best solution
of their unproven solves (use_incumbent()): only solves that pass rules 1-3, used tight tolerances,
recorded the model sense, found a solution (not one read from a gurobi_cl log) and violate nothing
by more than 1e-9 count (rule 3's looser bound for constraints and bounds is for proofs only), and
the best of their solution values v is used (lowest for a minimization model). A feasible solution
is not better than the optimum, so v's cutoff (v + 1e-7 for min) does not exclude it. For a minimization model (mirrored for maximization), with stored value s:
  - v < s beyond rule 4's rounding: flagged, solve again (s is not the optimum), unless s has a
    "*" (best known, not proven), which a better solution may beat: s is kept;
  - v within s's cutoff (v <= s + 1e-7 in double, or below s within its rounding): s is kept;
  - v > s + 1e-7 and v rounds to s at s's last digit (half a unit, half to even, of the exact
    double): v is written with a "*" (best found, not proven), listed separately in the report,
    unless s does not look rounded (build_list.classify) or a gurobi_cl log proves a value that
    s's cutoff admits; then s is kept;
  - v further above s: s is kept, and a note at the end of the report says that s's cutoff
    excludes v.
The best bounds of unproven solves with tight tolerances are checked too: a bound above the cutoff
that stays (s + 1e-7, or v + 1e-7 when v is written) means that cutoff excludes the optimum (or the
solves disagree): flagged, solve again; so are solves that disagree on the model sense. Bounds
within float noise (four units in the last place of the stored value) of the cutoff do not count.
None of these flags can be accepted. For
proven rows, such a bound beyond the cutoff of the value that stays, or unproven solves of another
model sense, are flagged (solve again), and an unproven solution better than the proven value is
flagged as solves that disagree (can accept). A later proof that beats a "*" value (best known, including one
written here) beyond its rounding is flagged by rule 4 as beating the best known value (can accept):
a wrong proof would look the same. The written value differs from the stored one by less than half
a unit of its last digit; where the stored value was exact rather than rounded (it may look rounded,
e.g. 563.5), v may then be a non-optimal solution value, marked "*", whose cutoff is still safe.

The .solu file (default data/miplib2017-v38.solu; --solu FILE, --no-solu) is used only as a
cross-check; its values are never written. Every proven solve of an original row that has an =opt=
entry is compared with it, and flagged if they differ by more than max(1e-7, one unit in the .solu
value's last digit, 1e-12 * |value|) (the .solu values are printed decimals with their own
rounding). Rows whose =opt= value disagrees with the stored value beyond rounding (solu_mismatch)
are listed for information. .solu values are never used for _presolved rows.

--accept-flagged NAME,... writes named flagged rows anyway, after a look, but only for the flags
that judge the value: rule 4 (rounding), rule 6 (near-round tightening), rule 10 (a tightening that
rests on violations above 1e-9), solves that disagree, and a solve that disagrees with the .solu
file. Rules 1, 2, 3 and 5 concern how the row was solved and cannot be accepted: solve it again,
and neither can a row proven only with FeasibilityTol <= 1e-9.
The report marks each flag "can accept" or "solve again".
"""
import argparse
import csv
import math
import os
import sys
import tempfile
import shutil
from decimal import Decimal, InvalidOperation, ROUND_HALF_EVEN, localcontext

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from solu import (DEFAULT_SOLU, classify_solu, consistent_with_stored, parse_solu,  # noqa: E402
                  solu_disagrees, source_name)

BOM = b'\xef\xbb\xbf'
REL_TOL = 1e-9     # proven: |objective - bound| <= REL_TOL * max(1, |objective|)
NOOP_REL = 1e-12   # new value within this (relative) of the stored one: leave the row as it is
VIO_TOL = 1e-9     # largest integrality violation accepted (rule 3); any larger violation flags a tightening (rule 10)
FEAS_DEFAULT = 1e-6  # Gurobi's default FeasibilityTol: the most a constraint or bound violation may reach (issue #134)
CUTOFF_TOL = 1e-7  # vpc's cutoff tolerance around the stored value
TIGHT_TOL = 1e-9   # IntFeasTol at most this counts as tight (FeasibilityTol does not count; issue #131)
SUSPECT_FEAS = 1e-9  # a solve with FeasibilityTol at most this proves nothing (issue #131)
NEAR_ROUND = 1e-3  # rule 6: a tightening within this fraction of a unit in the stored value's last digit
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
    """True if the solve used IntFeasTol <= 1e-9. FeasibilityTol does not count: rules 3 and 10 check
    the solution's violations whatever it was, and FeasibilityTol=1e-9 made Gurobi 14.0.0 report
    wrong optima (issue #131)."""
    x = fnum(parse_params(row.get('params')).get('intfeastol'))
    return x is not None and x <= TIGHT_TOL


def suspect_solve(row):
    """True if the solve set FeasibilityTol <= 1e-9 (the last setting in params wins): Gurobi 14.0.0
    then reported wrong optima at gap 0 (issue #131: ger50-17-ptp-pop-3t "optimal" at 5531.29 and at
    7303.94 against a clean 5219.444 solution), so its optimality proof is not trusted. Its solution
    is still a solution: with violations within rule 3 it counts as a best found value. The best
    bound of such a solve that stopped early (time limit) still counts in the bound checks, which
    can only add flags, never write a value. Values above 1e-9 and below Gurobi's default 1e-6 are
    untested and do not count (SUSPECT_FEAS)."""
    x = fnum(parse_params(row.get('params')).get('feasibilitytol'))
    return x is not None and x <= SUSPECT_FEAS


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
    """Current solve_optima.py output (a missing model sense is caught by choose_solve())."""
    return all(row.get(c) for c in ('params', 'file_variant'))


def near_round_tightening(new, stored, stored_num, sense, noise_exempt=True):
    """Rule 6: new tightens the cutoff (by any amount), yet sits within 1e-3 of a unit in the stored
    value's last digit (e.g., 46.74999866786624 for 46.75, 2984.4999999 for 2984.5): with large
    objective coefficients, a violation within the 1e-9 tolerances can still move the objective by
    more than 1e-7, and a tiny tightening leaves almost no slack below a round stored value.
    A tightening within float noise or 1e-12 (relative) is exempt when the stored value is kept
    (noise_exempt), but not when it would be written."""
    if stored_num is None or not tightens(new, stored_num, sense):
        return False
    gap = abs(new - stored_num)
    if noise_exempt and gap <= NOOP_REL * max(1.0, abs(stored_num)):
        return False  # float noise; the stored value is kept
    try:
        unit = 10.0 ** Decimal(stored.rstrip('*').strip()).as_tuple().exponent
    except (InvalidOperation, TypeError, OverflowError):
        return False
    return gap < NEAR_ROUND * unit


def row_sense(row):
    try:
        return int(float(row.get('model_sense')))
    except (TypeError, ValueError, OverflowError):
        return 0


def row_vio(row):
    """The solution's largest violation: max_vio, or a larger constr_vio, bound_vio or int_vio if
    one is recorded (None without max_vio). Rule 10 flags a tightening when this is above 1e-9."""
    vio = fnum(row.get('max_vio'))
    if vio is None:
        return None
    parts = [fnum(row.get(k)) for k in ('constr_vio', 'bound_vio', 'int_vio')]
    return max([vio] + [x for x in parts if x is not None])


def feas_allowance(row):
    """Rule 3's bound on constraint and bound violations: the solve's FeasibilityTol (the last
    setting in params wins; Gurobi's default 1e-6 if none is named), at most 1e-6 and at least
    1e-9 (issue #134)."""
    x = fnum(parse_params(row.get('params')).get('feasibilitytol'))
    if x is None or x < 0:
        x = FEAS_DEFAULT
    return max(VIO_TOL, min(x, FEAS_DEFAULT))


def vio_problem(row):
    """Why rule 3 rules the row out ('' if it does not; None if no violation is recorded). The
    integrality violation must be at most 1e-9, and the constraint and bound violations (and
    max_vio, which covers all three) at most feas_allowance(); a violation equal to it counts as
    within, as in Gurobi. Without all three of constr_vio, bound_vio and int_vio, every recorded
    violation must be at most 1e-9, as before issue #134."""
    vio = row_vio(row)
    if vio is None:
        return None
    parts = [fnum(row.get(k)) for k in ('constr_vio', 'bound_vio', 'int_vio')]
    if any(x is None for x in parts):
        if vio > VIO_TOL:
            return 'solution violates constraints, bounds or integrality by %.3g (> %g)' % (vio, VIO_TOL)
        return ''
    cv, bv, iv = parts
    if iv > VIO_TOL:
        return 'solution violates integrality by %.3g (> %g)' % (iv, VIO_TOL)
    allow = feas_allowance(row)
    cb = max(fnum(row.get('max_vio')), cv, bv)
    if cb > allow:
        return 'solution violates constraints or bounds by %.8g (> FeasibilityTol %g)' % (cb, allow)
    return ''


def valid_solve(name, row):
    """True if the row passes rules 1-3 (current format, listed variant, violations recorded and
    within rule 3's bounds)."""
    return (is_new_format(row) and row.get('file_variant') == listed_variant(name)
            and vio_problem(row) == '')


def agree_tol(v):
    """Two proofs agree if within this: at most the 1e-7 cutoff tolerance (1e-9 relative below
    100 in magnitude), but never below float noise (1e-15 relative)."""
    return max(min(REL_TOL * max(1.0, abs(v)), CUTOFF_TOL), 1e-15 * abs(v))


def weaker(a, b, sense):
    """True if a is a weaker cutoff than b by more than agree_tol (any difference if the sense is
    unknown)."""
    tol = agree_tol(b)
    if sense == 1:
        return a > b + tol
    if sense == -1:
        return a < b - tol
    return abs(a - b) > tol


def log_slack(v):
    """How far the true optimum can be from a value read from a gurobi_cl log, which prints %.12e:
    half a unit in its 13th significant digit."""
    if not v or not math.isfinite(v):
        return 0.0
    return 0.5 * 10.0 ** (int(('%.12e' % abs(v)).split('e')[1]) - 12)


FLOAT_ULPS = 2  # two doubles at most this many units in the last place apart count as the same value


def already_exact(new, text, stored, stored_num, sense):
    """True if the stored text can stay: the same text; a tightening of at most two units in the
    last place of a double (float noise) or within 1e-12 (relative); or a loosening of at most two
    units in the last place or within 1e-12 (relative) that the cutoff built from the stored value
    (stored + 1e-7 for min, stored - 1e-7 for max, computed in double) still covers (issue #128).
    Any other loosening is written: from about 1e5 in magnitude 1e-12 relative exceeds 1e-7, so the
    cutoff test decides, and above about 1.07e9 even one unit in the last place exceeds 1e-7
    (stored + 1e-7 == stored in double), so the cutoff would cut off the optimum."""
    if text == stored:
        return True
    if stored_num is None:
        return False
    if new == stored_num:
        return True
    gap = abs(new - stored_num)
    # (two ulps is below 1e-12 relative at every magnitude, so the ulp test only documents intent)
    noise = (gap <= FLOAT_ULPS * math.ulp(max(abs(new), abs(stored_num)))
             or gap <= NOOP_REL * max(1.0, abs(stored_num)))
    if sense in (1, -1) and tightens(new, stored_num, sense):
        return noise
    covered_min = new <= stored_num + CUTOFF_TOL
    covered_max = new >= stored_num - CUTOFF_TOL
    covered = covered_min if sense == 1 else covered_max if sense == -1 else (covered_min and covered_max)
    return noise and covered


def plausible(name, row):
    """Not ruled out by rules 2-3 (a first-version row records neither the variant nor max_vio)."""
    return (row.get('file_variant') in (None, '', listed_variant(name))
            and not vio_problem(row))


def log_proof(row):
    """The objective of an OPTIMAL row read from the gurobi_cl log (about 13 digits, so never written,
    but still evidence that a value is too strong), else None."""
    if 'values from the log' not in (row.get('note') or ''):
        return None
    v, _ = proven(dict(row, note=''))
    return v


def from_log(row):
    return 'values from the log' in (row.get('note') or '')


def finite_value(row, key):
    """The row's value in column key, unless missing, infinite or Gurobi's 1e100 (no solution)."""
    x = fnum(row.get(key))
    return x if x is not None and abs(x) < 1e99 else None


def rounds_to(v, stored):
    """True if v rounded to the stored value's last digit (half to even; for E notation, its last
    significant digit) gives exactly the stored value: v is within half a unit of it."""
    try:
        with localcontext() as ctx:
            ctx.prec = 80
            d = Decimal(stored.rstrip('*').strip())
            nd = Decimal(v)  # the exact double
            return (d.is_finite() and nd.is_finite()
                    and nd.quantize(Decimal(1).scaleb(d.as_tuple().exponent), rounding=ROUND_HALF_EVEN) == d)
    except (InvalidOperation, ValueError, OverflowError, TypeError):
        return False


def starred(stored):
    return stored.rstrip().endswith('*')


def valid_incumbent(name, row):
    """An unproven solve whose best solution may refine the stored value: rules 1-3 (current
    format, listed variant, violations recorded), every violation at most 1e-9 (rule 3's looser
    bound for constraints and bounds is for proofs only: a solution that violates a constraint by
    1e-6 may be better than the optimum), tight tolerances, a known sense, and a solution value not
    read from a gurobi_cl log. A proof from a solve with FeasibilityTol <= 1e-9
    (suspect_solve) counts here as an unproven solve: its solution is still a solution (rule 9)."""
    return ((proven(row)[0] is None or suspect_solve(row)) and not from_log(row) and valid_solve(name, row)
            and row_vio(row) <= VIO_TOL
            and tight_tolerances(row) and row_sense(row) in (1, -1)
            and finite_value(row, 'objective') is not None)


def best_incumbent(name, rows):
    """(value, sense, note): the best solution value among the valid unproven solves (the lowest
    for a minimization model, the highest for a maximization model), or None with a reason."""
    inc = [(finite_value(r, 'objective'), r) for r in rows if valid_incumbent(name, r)]
    if not inc:
        return None, 0, ''
    senses = set(row_sense(r) for _, r in inc)
    if len(senses) != 1:
        return None, 0, 'best found solutions with differing model senses'
    sense = senses.pop()
    v = min(x for x, _ in inc) if sense == 1 else max(x for x, _ in inc)
    return v, sense, ''


def choose_solve(name, good):
    """(value, row, soft_flags, sense, proofs) from the proven rows of one instance.

    Current-format rows supersede first-version rows, and rows that pass rules 1-3 supersede the
    rest (if none passes, the last row is returned and check_row flags it). sense is the model
    sense (1 min, -1 max) the valid rows agree on, or 0 if any is unknown or they differ (check_row
    then flags the row, solve again). Among the valid rows, those with tight tolerances decide
    the value, and the weakest cutoff among them is written; with none, the weakest valid row
    (rule 5 then flags it if it tightens). Flagged, can be accepted: tight solves that disagree
    with each other by more than min(1e-7, 1e-9 * max(1, |v|)), and any other solve that proves a
    weaker value than the one written (loose tolerances can make a value too strong, never too
    weak, so that points to an error in the value written). proofs lists the values of every
    plausible row (loose, first-version, or missing max_vio included; the wrong variant or a
    violation beyond rule 3 rules a row out), for main() to check against the cutoff of the value
    that stays."""
    every = good
    proofs = [v for v, r in every if plausible(name, r)]
    if any(is_new_format(r) for _, r in good):
        good = [(v, r) for v, r in good if is_new_format(r)]
    valid = [(v, r) for v, r in good if valid_solve(name, r)]
    if not valid:
        v, r = good[-1]
        return v, r, [], row_sense(r), proofs
    tight = [(v, r) for v, r in valid if tight_tolerances(r)]
    pool = tight or valid
    senses = set(row_sense(r) for _, r in valid)
    sense = senses.pop() if len(senses) == 1 else 0
    if sense not in (1, -1):
        sense = 0
    soft = []
    vals = [v for v, _ in pool]
    if max(vals) - min(vals) > agree_tol(max(vals, key=abs)):
        soft.append('%ssolves disagree: %s' % ('tight ' if tight else '', ' '.join('%.17g' % g for g in vals)))
    if sense == 1:
        new, row = max(pool, key=lambda vr: vr[0])
    elif sense == -1:
        new, row = min(pool, key=lambda vr: vr[0])
    else:
        new, row = pool[-1]
    return new, row, soft, sense, proofs


def covered(v, base, sense):
    """True if the cutoff built from base (base + 1e-7 for min, base - 1e-7 for max, computed in
    double, as vpc does) still admits a solution of value v."""
    if sense == 1:
        return v <= base + CUTOFF_TOL
    if sense == -1:
        return v >= base - CUTOFF_TOL
    return False


def excluded(v, base, sense, e=0.0):
    """True if the cutoff built from base would exclude a solution of value v by more than e (for a
    value read from a log: e = log_slack(v) means it surely excludes the true value, e =
    -log_slack(v) that it may)."""
    if sense == 1:
        return v > base + CUTOFF_TOL + e
    if sense == -1:
        return v < base - CUTOFF_TOL - e
    return False


def weaker_proofs(proofs, new, base, sense, from_log=False):
    """The proofs weaker than new by more than agree_tol (new is the weakest of the deciding rows, so
    only a loose, superseded or incomplete row can be), or not admitted by the cutoff of base, the
    value that stays (above about 1e8 in magnitude float noise alone can exceed the 1e-7 slack).
    A value read from a log counts only if it is weaker whatever its 13th digit (log_slack)."""
    if sense not in (1, -1):
        return []
    out = []
    for v in proofs:
        e = log_slack(v) if from_log else 0.0
        beyond = v > new + agree_tol(new) + e if sense == 1 else v < new - agree_tol(new) - e
        if beyond or excluded(v, base, sense, e):
            out.append(v)
    return out


def check_row(name, new, stored, stored_num, row, sense, kept=True):
    """(reason, acceptable): why to flag a proven row instead of writing it ('' to write it), and
    whether --accept-flagged may override it. Of the rules checked here, only 4, 6 and 10 (judgments
    about the value) can be accepted; rules 1-3 and 5 (how the row was solved) cannot. Rules 7 and
    8, which can be accepted too, are added by choose_solve() and main(). kept: the stored value
    stays if this row is not flagged (a noise-level tightening is then not judged by rules 6 and
    10). Rule 9 (FeasibilityTol <= 1e-9, solve again) is applied in main() before a row gets here."""
    if not is_new_format(row):
        return 'older solve_optima.py output (no violations, tolerances or file variant recorded); solve again', False
    variant = row.get('file_variant') or ''
    if variant != listed_variant(name):
        return 'solved file %s is the %s variant, not the listed %s one' % (
            row.get('file') or '?', variant or 'unknown', listed_variant(name)), False
    vp = vio_problem(row)
    if vp is None:
        return 'no violation recorded', False
    if vp:
        return vp, False
    if sense not in (1, -1):
        return 'model sense unknown or differs between solves; solve again', False
    if tightens(new, stored_num, sense) and not tight_tolerances(row):
        return 'would tighten the cutoff, but IntFeasTol was not <= %g (%s)' % (
            TIGHT_TOL, row.get('params') or 'no params recorded'), False
    soft = []
    if tightens(new, stored_num, sense) and row_vio(row) > VIO_TOL and not kept:
        # rule 10: rule 3 allows violations up to FeasibilityTol, but a slightly infeasible solution
        # may be better than the optimum, so a look decides before it tightens the cutoff
        soft.append('tightens the cutoff, but the solution violates constraints or bounds by %.3g (> %g), '
                    'so the value may be slightly too strong' % (row_vio(row), VIO_TOL))
    if not consistent_with_stored(new, stored):
        if starred(stored) and tightens(new, stored_num, sense):
            # a "*" value is a best known solution: a proof may beat it, but a wrong proof (wrong
            # model, too-strong value) would look the same, so a look decides
            soft.append('beats the stored best known value ("*") beyond its rounding, as a sound proof may')
        else:
            soft.append('disagrees with the stored value beyond rounding')
    if near_round_tightening(new, stored, stored_num, sense, noise_exempt=kept):
        soft.append('tightens the cutoff by %.3g, just %s the stored value' % (
            abs(new - stored_num), 'below' if sense == 1 else 'above'))
    return '; '.join(soft), True


def split_line(line):
    """bytes line -> (name, value, rest_without_eol, eol)."""
    body = line.rstrip(b'\r\n')
    eol = line[len(body):]
    parts = body.split(b',', 2)
    while len(parts) < 3:
        parts.append(None)
    return parts[0], parts[1] if parts[1] is not None else b'', parts[2], eol


def bound_excludes(b, base, sense):
    """True if the cutoff built from base excludes the best bound b by more than float noise (four
    units in the last place of base: above about 1e9 in magnitude one unit exceeds 1e-7)."""
    return excluded(b, base, sense, 4 * math.ulp(base))


def use_incumbent(name, stored, stored_num, rows, bounds, log_vals=(), rounded=True):
    """What to do with an instance that no solve proved, from the best solution of its unproven
    solves (valid_incumbent) and their best bounds (tight tolerances only). A feasible solution's
    value v is not better than the optimum (v >= opt for a minimization model, up to the 1e-9
    tolerances), so v's cutoff (v + 1e-7) does not exclude the optimum. Returns ('write', text, v),
    ('flag', reason, shown) or ('keep', note), where shown labels the value the flag is about.
    Stated for a minimization model, mirrored for a maximization model:
    - solves that disagree on the model sense: flag (solve again);
    - a best bound above the cutoff that stays (stored + 1e-7, or v + 1e-7 when v is written): that
      cutoff excludes the optimum, or the solves disagree: flag (solve again);
    - v below the stored value beyond its rounding (rule 4): the stored value is not the optimum:
      flag (solve again), unless the stored value has a "*" (best known, not proven), which a
      better solution may beat: keep it, its cutoff admits v;
    - v within the stored cutoff (v <= stored + 1e-7, in double, or below the stored value within
      its rounding): the stored cutoff already admits a solution, so it cannot exclude the optimum:
      keep;
    - v above the stored cutoff and rounding to the stored value (within half a unit in its last
      digit): write v with a "*" (best found, not proven), since its cutoff is safe and it differs
      from the stored value only within the stored rounding;
    - v above the stored value beyond half a unit: keep, and say that the stored cutoff excludes v
      (the solve has not reached the optimum, or the stored value is too strong; a proof decides);
    - a stored value that is not a number: "Infeasible" with a solution is flagged (solve again);
      otherwise keep, with the best found value in the note."""
    v, sense, note = best_incumbent(name, rows)
    senses = set(sn for _, sn in bounds) | ({sense} if v is not None else set())
    if note or len(senses) > 1:
        return ('flag', 'unproven solves disagree on the model sense; solve again', 'model senses differ')
    if stored_num is None:
        if v is not None and stored.rstrip('*').strip().lower().startswith('infeas'):
            return ('flag', 'an unproven solve found a solution (best found %.17g), but the stored value says '
                    'infeasible; solve again' % v, 'best found %.17g' % v)
        return ('keep', 'best found %.17g; stored value is not a number' % v if v is not None else '')
    vb = [b for b, sn in bounds if sn == sense] if v is not None else [b for b, _ in bounds]
    bsense = sense if v is not None else (senses.pop() if senses else 0)

    def bound_flag(base, what):
        bad = sorted(set(b for b in vb if bound_excludes(b, base, bsense)))
        if not bad:
            return None
        return ('flag', 'the best bound of an unproven solve (%s) is beyond the cutoff of the %s: %s; solve again'
                % (' '.join('%.17g' % b for b in bad), what,
                   'the solves disagree' if what.startswith('best') else 'that cutoff excludes the optimum'),
                'bound %.17g' % bad[0])
    if v is None:
        return bound_flag(stored_num, 'stored value') or ('keep', '')
    if tightens(v, stored_num, sense) and not consistent_with_stored(v, stored):
        if not starred(stored):
            return ('flag', 'a solution of an unproven solve (best found %.17g) is better than the stored value '
                    'beyond its rounding, so the stored value is not the optimum; solve again' % v,
                    'best found %.17g' % v)
        return (bound_flag(stored_num, 'stored value')
                or ('keep', 'best found %.17g, better than the stored best known value; its cutoff admits it' % v))
    if covered(v, stored_num, sense):
        return (bound_flag(stored_num, 'stored value')
                or ('keep', 'best found %.17g, which the stored value\'s cutoff admits' % v))
    if not rounds_to(v, stored):
        return (bound_flag(stored_num, 'stored value')
                or ('keep', 'best found %.17g is not within half a unit of the stored value, and the stored cutoff '
                    'excludes it: the solve has not reached the optimum, or the stored value is too strong; '
                    'a proof decides' % v))
    res = bound_flag(v, 'best found solution (%.17g)' % v)
    if res:
        return res
    if log_vals:
        return ('keep', 'best found %.17g rounds to the stored value, but a gurobi_cl log proves a value '
                'that the stored cutoff admits; kept' % v)
    if not rounded:
        return ('keep', 'best found %.17g rounds to the stored value, but the stored value does not look '
                'rounded (build_list.py), so it is not replaced; the stored cutoff excludes it: the '
                'solve has not reached the optimum, or the stored value is too strong; a proof decides' % v)
    return ('write', format_value(v) + '*', v)


def main():
    here = os.path.dirname(os.path.abspath(__file__))
    vpc = os.path.abspath(os.path.join(here, '..', '..'))
    ap = argparse.ArgumentParser(
        description='Merge proven optima, and safe best found values, into data/ip_obj.csv (issue #112).')
    ap.add_argument('solves', nargs='+', help='CSV file(s) written by solve_optima.py')
    ap.add_argument('--solu', default=os.path.normpath(DEFAULT_SOLU),
                    help='MIPLIB .solu file, used only to cross-check proven solves against its =opt= values '
                         '(never written) (default: %(default)s)')
    ap.add_argument('--no-solu', action='store_true', help='do not use a .solu file')
    ap.add_argument('--ip-obj', default=os.path.join(vpc, 'data', 'ip_obj.csv'))
    ap.add_argument('--list', default=os.path.join(here, 'rounded_instances.csv'),
                    help='the list that was solved, to report lines with no solve (default: %(default)s)')
    ap.add_argument('--out', default=None, help='write here instead of overwriting --ip-obj')
    ap.add_argument('--dry-run', action='store_true', help='report only; write nothing')
    ap.add_argument('--accept-flagged', default='',
                    help='comma-separated names to write even if flagged, for the flags marked "can accept" '
                         '(rounding, near-round tightening, a tightening that rests on violations, solves or .solu '
                         'disagree); other flags stay')
    ap.add_argument('--verbose', '-v', action='store_true', help='print every updated row')
    args = ap.parse_args()
    accept = set(s.strip() for s in args.accept_flagged.split(',') if s.strip())
    if args.no_solu or (args.solu == os.path.normpath(DEFAULT_SOLU) and not os.path.exists(args.solu)):
        args.solu = ''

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
    solu_opt, solu_mismatch, solu_src = {}, [], ''  # solu_opt: name -> =opt= value (cross-check only)
    if args.solu:
        solu = parse_solu(args.solu)
        solu_src = source_name(args.solu)
        for name, i in names_in_file.items():
            stored_ = split_line(lines[i])[1].decode('utf-8').strip()
            if name.endswith(PRES_SUFFIX) or not classify(stored_)[0]:
                continue
            case, val, _ = classify_solu(name, stored_, solu)
            if case in ('solu_opt', 'solu_same', 'solu_mismatch'):
                solu_opt[name] = val
            if case == 'solu_mismatch':
                solu_mismatch.append((name, stored_, val))

    updated, unchanged, flagged, not_proven = [], [], [], []
    pres_solved, accept_ignored, accepted, n_checked = [], [], [], 0
    updated_inc = []  # written from the best solution of unproven solves
    excl_found = []  # not proven, and the stored cutoff excludes a found solution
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
        good, reasons, suspect = [], [], []
        for r in rows:
            v, why = proven(r)
            if v is not None and suspect_solve(r):
                suspect.append((v, r))  # issue #131: not a proof
            elif v is not None:
                good.append((v, r))
            else:
                reasons.append(why)
        stored_num = fnum(stored.rstrip('*'))
        log_rows = [(log_proof(r), r) for r in rows if plausible(name, r)]
        suspect += [(v, r) for v, r in log_rows if v is not None and suspect_solve(r)]
        log_rows = [(v, r) for v, r in log_rows if v is not None and not suspect_solve(r)]
        log_vals = [v for v, _ in log_rows]
        # best bounds of the unproven solves (not read from a log): the optimum is at least this
        # for a minimization model (at most, for a maximization model), so a cutoff below it
        # excludes the optimum
        bounds = [(finite_value(r, 'best_bound'), row_sense(r)) for r in rows
                  if proven(r)[0] is None and not from_log(r) and plausible(name, r)
                  and tight_tolerances(r) and row_sense(r) in (1, -1)]
        bounds = [(b, sn) for b, sn in bounds if b is not None]
        rule9 = ''
        if not good and not log_vals and suspect:
            valid_s = [(x, r) for x, r in suspect if valid_solve(name, r)]
            if valid_s:
                # the only proofs come from solves with FeasibilityTol <= 1e-9, which gave wrong
                # optima on Gurobi 14.0.0 (issue #131): nothing is written, whatever the value; their
                # solutions still count as best found values, so use_incumbent() below adds its notes
                rule9 = ('proven only by a solve with FeasibilityTol <= %g (%s), which gave wrong optima on '
                         'Gurobi 14.0.0 (issue #131), so nothing is written and the stored value stays; solve '
                         'again with FeasibilityTol at its default' % (SUSPECT_FEAS, valid_s[-1][1].get('params') or '?'))
                rule9_v = valid_s[-1][0]
                if len(set(row_sense(r) for _, r in valid_s) - {0}) != 1 or any(row_sense(r) == 0 for _, r in valid_s):
                    rule9 += '; the model sense is unknown or differs between solves'
            else:
                # rules 1-3 already rule these rows out: keep them as before, so the flag gives that reason
                good = [(x, r) for x, r in suspect if not from_log(r)]
                log_rows = [(x, r) for x, r in suspect if from_log(r)]
                log_vals = [x for x, _ in log_rows]
        if not good:
            # only a gurobi_cl log may prove an optimum: never written, but flag a stored value
            # whose cutoff would exclude it
            log_senses = set(row_sense(r) for _, r in log_rows)
            lsense = log_senses.pop() if len(log_senses) == 1 else 0
            # 13 digits cannot certify a 1e-7 cutoff from 1e6 in magnitude up: flag what the
            # stored cutoff may exclude, whatever the log's 13th digit
            if lsense in (1, -1):
                bad = [v for v in log_vals if stored_num is not None
                       and excluded(v, stored_num, lsense, -log_slack(v))]
            else:
                bad = [v for v in log_vals if stored_num is not None
                       and abs(v - stored_num) + log_slack(v) > CUTOFF_TOL]
            if bad:
                flagged.append((name, stored, '%.17g' % bad[0],
                                'proven only in a gurobi_cl log (about 13 digits, never written)%s, and the '
                                'stored value\'s cutoff may exclude %s; solve again'
                                % ('' if lsense in (1, -1) else ' with the model sense unknown',
                                   ' '.join('%.17g' % g for g in sorted(set(bad)))), False))
                if name in accept:
                    accept_ignored.append(name)
                continue
            # the best solution found by solves that did not prove optimality (time limit, ...)
            res = use_incumbent(name, stored, stored_num, rows, bounds, log_vals,
                                bool(classify(stored.strip())[0]))
            if rule9:
                note = ('an unproven solve\'s best found value %s would otherwise be written (marked "*")' % res[1]
                        if res[0] == 'write' else res[1])
                flagged.append((name, stored, '%.17g' % rule9_v, '; '.join(x for x in (rule9, note) if x), False))
                if name in accept:
                    accept_ignored.append(name)
                continue
            if res[0] == 'keep' and 'stored cutoff excludes it' in res[1]:
                excl_found.append((name, stored, res[1]))
            if res[0] == 'write':
                _, text, v = res
                new_lines[i] = nm + b',' + text.encode('utf-8') + (b',' + rest if rest is not None else b'') + eol
                updated_inc.append((name, stored, text))
                continue
            if res[0] == 'flag':
                flagged.append((name, stored, res[2], res[1], False))
                if name in accept:
                    accept_ignored.append(name)
                continue
            why = ('OPTIMAL but read from the gurobi_cl log (about 13 digits only)'
                   if log_vals else reasons[-1])
            not_proven.append((name, '; '.join(x for x in (why, res[1]) if x)))
            continue
        new, row, soft, sense, proofs = choose_solve(name, good)
        if name in solu_opt:
            n_checked += 1
            if solu_disagrees(new, solu_opt[name]):
                soft.append('disagrees with %s (=opt= %s)' % (solu_src, solu_opt[name]))
        star = '*' if stored.rstrip().endswith('*') else ''
        text = format_value(new) + star
        # never keep a stored value whose cutoff excludes a proof, even as float noise: the solved
        # value (whose cutoff may admit it) is then written, or flagged
        bound_vals = [b for b, sn in bounds if sn == sense]
        stored_excl = (stored_num is not None and sense in (1, -1)
                       and (any(excluded(v, stored_num, sense) for v in proofs)
                            or any(bound_excludes(b, stored_num, sense) for b in bound_vals)
                            or any(excluded(v, stored_num, sense, log_slack(v)) for v in log_vals)))
        keep = (valid_solve(name, row) and sense in (1, -1) and not stored_excl
                and already_exact(new, text, stored, stored_num, sense))
        base = stored_num if keep else new
        weak = []
        if valid_solve(name, row):  # otherwise nothing is written; the note below covers the stored value
            weak = ([(v, 0.0) for v in weaker_proofs(proofs, new, base, sense)]
                    + [(v, log_slack(v)) for v in weaker_proofs(log_vals, new, base, sense, True)])
        # a valid unproven solve that found a solution better than the proven value (beyond the
        # tolerance within which proofs agree): the solves disagree (rule 7)
        inc_v, inc_sense, _ = best_incumbent(name, rows)
        if (valid_solve(name, row) and inc_v is not None and inc_sense == sense
                and tightens(inc_v, new + (-1 if sense == 1 else 1) * agree_tol(new), sense)):
            soft.append('an unproven solve found a better solution (best found %.17g) than the proven value, so '
                        'the solves disagree' % inc_v)
        if weak:
            # a kept stored value admits every proof (stored_excl), so it is the solved value that
            # may be too strong; the stays note says when the stored cutoff excludes a proof
            soft.append('another solve (loose tolerances, an older or incomplete record, or a gurobi_cl log) '
                        'proves a weaker value (%s), so the solved value may be too strong'
                        % ' '.join('%.17g' % g for g, _ in weak))
        # the best bound of an unproven solve beyond the cutoff of the value that stays: the solves
        # disagree (a bound is never beyond the optimum); this cannot be accepted
        bound_bad = sorted(set(b for b in bound_vals if bound_excludes(b, base, sense)))
        # (a kept stored value admits every bound: stored_excl)
        bound_note = ('the best bound of an unproven solve (%s) is beyond the cutoff of the solved value: the '
                      'solves disagree; solve again' % ' '.join('%.17g' % b for b in bound_bad)) if bound_bad else ''
        # unproven solves (with a solution or a bound) of another model sense than the proof
        other = (set(sn for _, sn in bounds)
                 | set(row_sense(r) for r in rows if valid_incumbent(name, r))) - {sense}
        if other and sense in (1, -1):
            bound_bad = bound_bad or [None]
            bound_note = '; '.join(x for x in (bound_note, 'unproven solves record another model sense than '
                                               'the proof; solve again') if x)

        if not soft and keep and not bound_bad:
            unchanged.append(name)
            continue
        # if this row is flagged, the stored value stays: say so when its cutoff excludes a proof
        stays, bstays = [], []
        if not keep and stored_num is not None:
            if sense in (1, -1):
                stays = ([v for v in proofs if excluded(v, stored_num, sense)]
                         + [v for v in log_vals if excluded(v, stored_num, sense, log_slack(v))])
                bstays = [b for b in bound_vals if bound_excludes(b, stored_num, sense)]
            else:  # sense unknown: either side of the stored value may be cut off
                bstays = []
                stays = ([v for v in proofs if abs(v - stored_num) > CUTOFF_TOL]
                         + [v for v in log_vals if abs(v - stored_num) - log_slack(v) > CUTOFF_TOL])
        excl = []
        if stays:
            excl.append('%s proven value(s) %s' % ('excludes' if sense in (1, -1) else
                                                   'may exclude (model sense unknown)',
                                                   ' '.join('%.17g' % g for g in sorted(set(stays)))))
        if bstays:
            excl.append('excludes the best bound(s) %s of unproven solves'
                        % ' '.join('%.17g' % g for g in sorted(set(bstays))))
        stays_note = ('until a value is written, the stored value stays, and its cutoff %s'
                      % ' and '.join(excl)) if excl else ''
        why, acceptable = check_row(name, new, stored, stored_num, row, sense, kept=keep)
        if not acceptable or bound_bad:
            flagged.append((name, stored, '%.17g' % new,
                            '; '.join(x for x in [why] + soft + [bound_note, stays_note] if x), False))
            if name in accept:
                accept_ignored.append(name)
            continue
        why = '; '.join(x for x in soft + [why] if x)
        if why and name not in accept:
            flagged.append((name, stored, '%.17g' % new, '; '.join(x for x in [why, stays_note] if x), True))
            continue
        if keep or text == stored:
            if why:
                accepted.append((name, 'stored value kept', why))
            unchanged.append(name)
            continue
        if why:
            accepted.append((name, 'written', why))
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
    print('Updated (best found, not proven): %d (the best solution of a solve that stopped before proving '
          'optimality; it rounds to the stored value, whose cutoff did not cover it; marked "*")' % len(updated_inc))
    if args.verbose:
        for n, a, b in updated_inc:
            print('    %-40s %s -> %s' % (n, a, b))
    print('Already exact:  %d (same text, or within float noise or 1e-12 relative and covered by the cutoff)'
          % len(unchanged))
    print('Flagged:        %d (not written; --accept-flagged NAME writes a row marked "can accept" after a '
          'look; a row marked "solve again" cannot be accepted)' % len(flagged))
    for n, a, b, why, ok in flagged:
        shown = ('solved %s' % b) if b[:1] in '-+.0123456789' else b  # incumbent flags label their value
        print('    %-40s stored %s, %s: %s [%s]' % (n, a, shown, why, 'can accept' if ok else 'solve again'))
    if accept_ignored:
        print('    --accept-flagged ignored for %s (flag cannot be accepted)' % ' '.join(accept_ignored))
    unused = sorted(accept - set(n for n, _, _ in accepted) - set(accept_ignored))
    if unused:
        print('    --accept-flagged named %s, not flagged here (typo, or nothing to accept)' % ' '.join(unused))
    if accepted:
        print('Accepted:       %d flagged row(s) named in --accept-flagged (counted above as updated or '
              'already exact)' % len(accepted))
        for n, what, why in accepted:
            print('    %-40s %s: %s' % (n, what, why))
    if args.solu:
        print('Cross-checked:  %d proven solve(s) against %s =opt= values (disagreeing ones are flagged; '
              '.solu values are never written)' % (n_checked, solu_src))
    print('Not proven:     %d (no OPTIMAL row with gap <= %g)' % (len(not_proven), REL_TOL))
    if args.verbose:
        for n, why in not_proven:
            print('    %-40s %s' % (n, why))
    print('Missing:        %d (in the list, no solve yet)' % len(missing))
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
    if excl_found:
        print('Note: %d not proven row(s) whose stored cutoff excludes a solution found by an unproven solve '
              '(the solve has not reached the optimum, or the stored value is too strong; prove them):'
              % len(excl_found))
        for n, a, why in excl_found:
            print('    %-40s stored %s: best found %s' % (n, a, why.split('best found ')[1].split(' ')[0]))
    stars = [n for n, a, b in updated if b.endswith('*')]
    if stars:
        print('Note: %d updated row(s) kept their "*" (best known, not proven) although the solve proved '
              'optimality: %s' % (len(stars), ' '.join(stars)))

    if args.dry_run:
        print('Dry run: nothing written.')
        return
    out = args.out or args.ip_obj
    if not updated and not updated_inc and out == args.ip_obj:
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
