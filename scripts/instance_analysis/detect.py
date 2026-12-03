"""Structural detector for network-design MIP classes.

Usage: python3 detect.py out.csv file1.mps[.gz] file2 ...

For each instance, reports features and a class label:
  tinui   : single-commodity fixed-charge network flow (FCNF) with VUB links f <= M y
            AND aggregated conflict knapsacks  k*y_i + sum_{j in N(i)} y_j <= k  on the design binaries
  fcnf    : FCNF structure without (enough) aggregated conflict knapsacks
  mcnd    : multicommodity design: each design binary linked (x_{k,a} <= y_a) to >=2 arc-flow vars
  none    : otherwise
"""
import sys, os, csv, time, collections, multiprocessing as mp
import numpy as np, scipy.sparse as sp
import highspy

INF = 1e20


def load(path):
    h = highspy.Highs(); h.setOptionValue('output_flag', False)
    st = h.readModel(path)
    lp = h.getLp(); A = lp.a_matrix_
    n, m = lp.num_col_, lp.num_row_
    M = sp.csc_matrix((np.array(A.value_), np.array(A.index_), np.array(A.start_)), shape=(m, n)).tocsr()
    integ = np.array(lp.integrality_) if len(lp.integrality_) else np.zeros(n)
    return dict(A=M, lb=np.array(lp.col_lower_), ub=np.array(lp.col_upper_),
                rl=np.array(lp.row_lower_), ru=np.array(lp.row_upper_), isint=np.array([t == highspy.HighsVarType.kInteger for t in lp.integrality_], dtype=bool) if len(lp.integrality_) else np.zeros(n, dtype=bool), n=n, m=m)


def features(path):
    t0 = time.time()
    d = load(path)
    A = d['A']; n, m = d['n'], d['m']
    isint = d['isint']
    binv = isint & (d['lb'] > -0.5) & (d['ub'] < 1.5) & (d['ub'] > 0.5)
    rl, ru = d['rl'], d['ru']
    indptr, ind, val = A.indptr, A.indices, A.data
    rowlen = np.diff(indptr)

    # 1. VUB links: 2-nnz rows, one binary y, one non-binary f, rhs 0, implying f <= M y (f >= 0)
    vub_of_y = collections.defaultdict(list)   # y -> [f]
    vub_f = set()
    for i in np.where(rowlen == 2)[0]:
        j0, j1 = ind[indptr[i]], ind[indptr[i] + 1]
        a0, a1 = val[indptr[i]], val[indptr[i] + 1]
        if not (binv[j0] or binv[j1]):
            continue
        le = ru[i] < INF and abs(ru[i]) < 1e-9 and rl[i] <= -INF
        ge = rl[i] > -INF and abs(rl[i]) < 1e-9 and ru[i] >= INF
        if not (le or ge) or a0 * a1 >= 0:
            continue
        # f is the var whose coefficient has the 'small side' sign: (le: positive) (ge: negative); y the other, must be binary
        if (le and a0 > 0) or (ge and a0 < 0):
            f, y = j0, j1
        else:
            f, y = j1, j0
        if not binv[y]:
            continue
        vub_of_y[y].append(f); vub_f.add(f)

    # 2. arc-like flow vars: within equality rows with all coefs +-1, var has equal number of +1 and -1
    eq = np.where((rl == ru))[0]
    pos = collections.Counter(); neg = collections.Counter()
    n_flow_rows = 0
    for i in eq:
        s = slice(indptr[i], indptr[i + 1]); v = val[s]
        if len(v) < 2 or not np.all(np.abs(np.abs(v) - 1) < 1e-9):
            continue
        if not (np.any(v > 0) and np.any(v < 0)):
            continue
        n_flow_rows += 1
        for j, a in zip(ind[s], v):
            (pos if a > 0 else neg)[j] += 1
    arc_like = {j for j in vub_f if pos[j] >= 1 and pos[j] == neg[j]}

    ys = [y for y, fs in vub_of_y.items() if any(f in arc_like for f in fs)]
    single = [y for y in ys if len(vub_of_y[y]) == 1]
    multi = [y for y in ys if len(vub_of_y[y]) >= 2]
    nbin = int(binv.sum())

    # 3. aggregated conflict knapsacks over binaries: one coef == rhs = k >= 2, the other coefs == 1, #others == k
    #    (also count pairwise conflicts y_i + y_j <= 1)
    design = set(ys)
    agg_rows = 0; agg_cover = set(); pair_rows = 0
    le_rows = np.where((ru < INF) & (rl <= -INF))[0]
    for i in le_rows:
        s = slice(indptr[i], indptr[i + 1]); cols = ind[s]; v = val[s]
        if len(cols) < 2 or not binv[cols].all():
            continue
        k = ru[i]
        if len(cols) == 2 and np.all(np.abs(v - 1) < 1e-9) and abs(k - 1) < 1e-9:
            pair_rows += 1; continue
        if k < 2 - 1e-9 or abs(k - round(k)) > 1e-9:
            continue
        big = np.abs(v - k) < 1e-9; one = np.abs(v - 1) < 1e-9
        if big.sum() == 1 and (big | one).all() and one.sum() == round(k):
            agg_rows += 1; agg_cover.add(int(cols[big][0]))
    agg_on_design = len(agg_cover & design)

    # coverage: fraction of ALL variables that are design binaries or arc-flow vars linked to them
    f_single = (len(single) + sum(1 for y in single if vub_of_y[y][0] in arc_like)) / max(n, 1)
    f_multi = (len(multi) + sum(sum(1 for f in vub_of_y[y] if f in arc_like) for y in multi)) / max(n, 1)
    f_agg = agg_on_design / max(len(single), 1)
    if f_multi >= 0.5:
        label = 'mcnd'
    elif f_single >= 0.5 and f_agg >= 0.5:
        label = 'tinui'
    elif f_single >= 0.5:
        label = 'fcnf'
    else:
        label = 'none'
    return dict(instance=os.path.basename(path).split('.')[0], rows=m, cols=n, nbin=nbin,
                ngenint=int((isint & ~binv).sum()), ncont=int((~isint).sum()),
                vub_links=len(vub_f), arc_like_flows=len(arc_like), flow_rows=n_flow_rows,
                design_single=len(single), design_multi=len(multi),
                agg_conflict_rows=agg_rows, agg_on_design=agg_on_design, pair_conflict_rows=pair_rows,
                cover_single=round(f_single, 3), cover_multi=round(f_multi, 3), frac_design_agg=round(f_agg, 3),
                label=label, secs=round(time.time() - t0, 1))


def safe(path):
    try:
        return features(path)
    except Exception as e:
        return dict(instance=os.path.basename(path).split('.')[0], label='ERROR:' + str(e)[:60])


if __name__ == '__main__':
    out = sys.argv[1]; files = sys.argv[2:]
    with mp.Pool(4) as pool:
        res = pool.map(safe, files, chunksize=1)
    keys = list(features.__code__.co_varnames)  # unused
    cols = ['instance', 'label', 'rows', 'cols', 'nbin', 'ngenint', 'ncont', 'vub_links', 'arc_like_flows', 'flow_rows',
            'design_single', 'design_multi', 'agg_conflict_rows', 'agg_on_design', 'pair_conflict_rows',
            'cover_single', 'cover_multi', 'frac_design_agg', 'secs']
    with open(out, 'w', newline='') as fh:
        w = csv.DictWriter(fh, fieldnames=cols, extrasaction='ignore'); w.writeheader()
        for r in res: w.writerow(r)
    for r in res:
        if r['label'] != 'none':
            print({k: r.get(k) for k in cols})
