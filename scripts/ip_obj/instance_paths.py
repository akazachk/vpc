"""Find instance files for scripts/ip_obj (used by build_list.py and solve_optima.py).

A list line names a model by its path relative to an instance root, e.g.
original/miplib2017/misc04 or presolved_gurobi/miplib2017/misc04_presolved, and the file is
<root>/<path>.mps, .mps.gz or .mps.bz2. find_instance() looks in each root, in order, for these
layouts, best first:

  exact        <root>/<prefix>/<set>/<name>.mps*            (the expected layout)
  other_set    <root>/<prefix>/*/<name>.mps*                (another set folder)
  flat         <root>/<name>.mps*                           (no prefix or set folder)
  one_level    <root>/*/<name>.mps*                         (one folder, any name)

"flat" is how the MIPLIB 2017 collection archive unpacks (<dir>/<name>.mps.gz). Only files named
exactly <name> are taken, so a presolved model (X_presolved) is never taken for its original (X)
or the other way round, and a file whose folders say the other variant (X under a presolved*
folder, or X_presolved under original/) is skipped: an original line only ever resolves to an
original file. All searches are bounded globs (at most two folder levels).
"""
import glob
import os

PREFIXES = ('original', 'presolved_gurobi')
EXTS = ('.mps', '.mps.gz', '.mps.bz2')
KINDS = ('exact', 'other_set', 'flat', 'one_level')


def strip_ext(p):
    for ext in EXTS + ('.lp.gz', '.lp'):
        if p.endswith(ext):
            return p[:-len(ext)]
    return p


def listed_variant(name):
    return 'presolved' if name.endswith('_presolved') else 'original'


def file_variant(path):
    """'presolved' or 'original' from the file name, or 'conflict' if its folders say otherwise."""
    name = strip_ext(os.path.basename(path))
    by_name = listed_variant(name)
    folders = os.path.normpath(os.path.dirname(path)).split(os.sep)
    if by_name == 'original' and any(f.startswith('presolved') for f in folders):
        return 'conflict'
    if by_name == 'presolved' and 'original' in folders:
        return 'conflict'
    return by_name


def _hits(pattern_stem):
    out = []
    for ext in EXTS:
        out += glob.glob(pattern_stem + ext)
    return sorted(set(h for h in out if os.path.isfile(h)))


def find_instance(roots, rel):
    """Return (file, root, kind, note); file is None if not found (note says why)."""
    rel = rel.strip('/')
    parts = rel.split('/')
    name = parts[-1]
    prefix = parts[0] if len(parts) >= 2 and parts[0] in PREFIXES else None
    set_ = parts[1] if len(parts) >= 3 else None
    want = listed_variant(name)
    ambiguous = []
    skipped = []
    for kind in KINDS:
        for root in roots:
            if kind == 'exact':
                hits = _hits(glob.escape(os.path.join(root, rel)))
            elif kind == 'other_set':
                if not prefix:
                    continue
                hits = _hits(os.path.join(glob.escape(root), prefix, '*', glob.escape(name)))
            elif kind == 'flat':
                hits = _hits(glob.escape(os.path.join(root, name)))
            else:
                hits = _hits(os.path.join(glob.escape(root), '*', glob.escape(name)))
            wrong = [h for h in hits if file_variant(h) != want]
            skipped += [os.path.relpath(h, root) for h in wrong]
            hits = [h for h in hits if h not in wrong]
            if not hits:
                continue
            if len(hits) > 1:
                # prefer the set folder named in the list, then the plain .mps over compressed copies
                same_set = [h for h in hits if set_ and os.path.basename(os.path.dirname(h)) == set_]
                stems = set(strip_ext(h) for h in hits)
                if len(same_set) >= 1 and len(set(strip_ext(h) for h in same_set)) == 1:
                    hits = same_set
                elif len(stems) == 1:
                    pass
                else:
                    ambiguous.append('%s: %s' % (kind, ' '.join(os.path.relpath(h, root) for h in hits)))
                    continue
            f = hits[0]
            note = '' if kind == 'exact' else 'found as %s (%s)' % (os.path.relpath(f, root), kind)
            return f, root, kind, note
    if ambiguous:
        return None, None, None, 'several candidates, none chosen: ' + '; '.join(ambiguous)
    note = 'not found in %s' % ', '.join(roots)
    if skipped:
        note += ' (skipped, folder says the other variant: %s)' % ' '.join(sorted(set(skipped)))
    return None, None, None, note


def set_folder(rel):
    """'original/miplib2017' for 'original/miplib2017/misc04'."""
    parts = rel.strip('/').split('/')
    return '/'.join(parts[:-1]) or '.'
