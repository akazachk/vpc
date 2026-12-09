"""MIPLIB .solu files and the rounding rule for scripts/ip_obj (used by build_list.py and
merge_optima.py, so that both apply the same rule to the same file).

A .solu file (e.g. miplib2017-v38.solu) has one line per instance:
  =opt=   name  value     optimal value
  =best=  name  value     best known value, not proven optimal
  =inf=   name            infeasible
  =unbd=  name            unbounded
  =unkn=  name            no known solution

classify_solu() compares a solu entry with a stored value of data/ip_obj.csv:
  solu_opt       =opt= with digits beyond the stored value's last digit, and agreeing with the
                 stored value within its rounding (see consistent_with_stored)
  solu_same      =opt= with no digits beyond the stored value's last digit, and equal to it:
                 "solu agrees, no extra digits"
  solu_mismatch  =opt= that disagrees with the stored value beyond rounding
  solu_best, solu_inf, solu_unbd, solu_unkn
                 the other kinds
  ''             no entry for the name (or the stored value is not a number)
Never apply it to a _presolved row: a presolved model's optimum can differ from the original's.

.solu values are never written into data/ip_obj.csv. They are printed decimals with their own
rounding (and solver output), and the true optimum can lie more than 1e-7 away (e.g.
drayage-25-23: .solu 101282.647018, a Gurobi proof 101282.6470184326). They serve two purposes:
  - build_list.py drops a solu_opt line from the solve list only when the stored value is already
    the weaker cutoff for the whole interval the .solu value stands for (stored_is_weaker()): for a
    minimization model stored >= solu + half a unit in the .solu value's last digit, for a
    maximization model stored <= solu - that half unit, with the sense read from the MPS file
    (mps_sense()). With the sense unknown, or when the .solu value is on the other side, the line
    stays on the list;
  - merge_optima.py cross-checks proven solves against =opt= values (solu_disagrees()).
"""
import os
from decimal import Decimal, InvalidOperation, ROUND_HALF_EVEN, localcontext

KINDS = {'=opt=': 'opt', '=best=': 'best', '=inf=': 'inf', '=unbd=': 'unbd', '=unkn=': 'unkn'}
DEFAULT_SOLU = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'data',
                            'miplib2017-v38.solu')



def parse_solu(path):
    """{name: (kind, value_text or '')}; kind is opt, best, inf or unkn. Later lines win."""
    out = {}
    with open(path, errors='replace') as fh:
        for line in fh:
            tok = line.split()
            if len(tok) < 2 or tok[0] not in KINDS:
                continue
            kind = KINDS[tok[0]]
            val = tok[2] if len(tok) >= 3 and kind in ('opt', 'best') else ''
            out[tok[1]] = (kind, val)
    return out


def source_name(path):
    return os.path.basename(path)


def _dec(text):
    try:
        d = Decimal(text.rstrip('*').strip())
    except (InvalidOperation, AttributeError):
        return None
    return d if d.is_finite() else None


def consistent_with_stored(new, stored):
    """True if rounding new (a float, or a decimal string) to the stored value's last digit gives
    the stored value, give or take one unit in that place (for E notation, its last significant
    digit)."""
    d = _dec(stored)
    if d is None:
        return False
    exp = d.as_tuple().exponent  # e.g. -3 for 2666.699, 9 for -3.2041E+13
    nd = _dec(new if isinstance(new, str) else repr(new))
    if nd is None:
        return False
    with localcontext() as ctx:
        ctx.prec = 80
        unit = Decimal(1).scaleb(exp)
        try:
            rounded = nd.quantize(unit, rounding=ROUND_HALF_EVEN)
        except InvalidOperation:
            return False
        return abs(rounded - d) <= unit


def extra_digits(value, stored):
    """True if the decimal string value has a nonzero digit beyond the stored value's last digit."""
    d, v = _dec(stored), _dec(value)
    if d is None or v is None:
        return False
    with localcontext() as ctx:
        ctx.prec = 80
        unit = Decimal(1).scaleb(d.as_tuple().exponent)
        try:
            return v.quantize(unit, rounding=ROUND_HALF_EVEN) != v
        except InvalidOperation:
            return False


def classify_solu(name, stored, solu):
    """(case, solu value text, note) for one row of data/ip_obj.csv; see the module docstring."""
    if name.endswith('_presolved') or name not in solu:
        return '', '', ''
    kind, val = solu[name]
    if kind != 'opt':
        return 'solu_' + kind, val, ''
    sd, vd = _dec(stored), _dec(val)
    if sd is None or vd is None:
        return '', val, 'not compared (not a number)'
    if extra_digits(val, stored):
        if consistent_with_stored(val, stored):
            return 'solu_opt', val, 'solu has more digits and agrees within rounding'
        return 'solu_mismatch', val, 'solu disagrees beyond rounding'
    if vd == sd:
        return 'solu_same', val, 'solu agrees, no extra digits'
    return 'solu_mismatch', val, 'solu disagrees beyond rounding'


def half_unit(text):
    """Half a unit in the last digit of a decimal string (5e-7 for 101282.647018)."""
    d = _dec(text)
    if d is None:
        return None
    return Decimal(1).scaleb(d.as_tuple().exponent) / 2


def stored_is_weaker(stored, solu_val, sense):
    """True if the stored value is a weaker cutoff than every value the .solu text can stand for:
    sense 1 (min): stored >= solu + half unit; -1 (max): stored <= solu - half unit. False if
    the sense is unknown (None)."""
    sd, vd, h = _dec(stored), _dec(solu_val), half_unit(solu_val)
    if sd is None or vd is None or sense not in (1, -1):
        return False
    with localcontext() as ctx:
        ctx.prec = 80
        return sd >= vd + h if sense == 1 else sd <= vd - h


def solu_disagrees(value, solu_val):
    """True if a proven value differs from a .solu =opt= value by more than max(1e-7, one unit in
    the .solu value's last digit, 1e-12 * |value|)."""
    h = half_unit(solu_val)
    if h is None:
        return False
    tol = max(1e-7, float(2 * h), 1e-12 * abs(value))
    return abs(value - float(solu_val)) > tol


def _open_text(path):
    if path.endswith('.gz'):
        import gzip
        return gzip.open(path, 'rt', errors='replace')
    if path.endswith('.bz2'):
        import bz2
        return bz2.open(path, 'rt', errors='replace')
    return open(path, errors='replace')


def mps_sense(path):
    """1 (min) or -1 (max) from an MPS file's OBJSENSE section (default min), read up to COLUMNS;
    None if the file cannot be read."""
    try:
        with _open_text(path) as fh:
            in_sense = False
            for line in fh:
                if not line.strip() or line.startswith('*'):
                    continue
                tok = line.split()
                if not line[0].isspace():
                    head = tok[0].upper()
                    if head == 'OBJSENSE':
                        if len(tok) > 1:  # free MPS: OBJSENSE MAX
                            return -1 if tok[1].upper().startswith('MAX') else 1
                        in_sense = True
                        continue
                    if head in ('COLUMNS', 'RHS', 'ENDATA'):
                        return 1
                    in_sense = False
                    continue
                if in_sense:
                    return -1 if tok[0].upper().startswith('MAX') else 1
    except (OSError, EOFError, ValueError):
        return None
    return 1
