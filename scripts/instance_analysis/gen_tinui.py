"""Generator for "tinui-class" instances (neos-4393408-tinui, neos-4387871-tavua, neos-4333464-siret).

Model (reverse-engineered from the MIPLIB instances):
  Grid graph on W x H points (optionally with random holes), moves = king (8 dirs) or king+knight (16 dirs).
  Every geometric edge gives two arcs (u->v, v->u).
  Variables: f_a >= 0 continuous flow, y_a binary build decision, per arc a; one source s, K sinks t_k with demand d_k.
  min  sum_a  fix_scale*len(a)*y_a + flow_scale*len(a)*f_a
  s.t. flow conservation (source supplies D = sum d_k, sink t_k absorbs d_k)
       f_a <= D * y_a                                      (written as  y_a - (1/D) f_a >= 0, as in tinui)
       "smooth routing": arc a=(u->v) conflicts with its reverse arc and with every arc b=(v->w) whose turn
       angle relative to a is >= max_turn (default 90 degrees). Conflicts written in the weak aggregated
       form used by the MIPLIB instances:   |N(a)| * y_a + sum_{b in N(a)} y_b <= |N(a)|
       (option --conflicts pairwise writes y_a + y_b <= 1 instead; useful as a control).
Presets: tinui (fixed+flow costs, 0.5*len each, king moves), tavua (fixed only, len), siret (fixed only, king+knight).
"""
import argparse, math, random, itertools


def build(W, H, moves='king', holes=0.0, nsinks=4, demand=(1, 30), fix_scale=1.0, flow_scale=0.0,
          max_turn=90.0, conflicts='aggregated', seed=0):
    rng = random.Random(seed)
    pts = [(x, y) for x in range(W) for y in range(H) if rng.random() >= holes]
    P = set(pts)
    dirs = [(1, 0), (0, 1), (1, 1), (1, -1)]
    if moves == 'king+knight':
        dirs += [(1, 2), (2, 1), (2, -1), (1, -2)]
    arcs = []
    for (x, y) in pts:
        for dx, dy in dirs:
            q = (x + dx, y + dy)
            if q in P:
                arcs.append(((x, y), q)); arcs.append((q, (x, y)))
    # keep largest connected component
    adj = {p: [] for p in pts}
    for u, v in arcs: adj[u].append(v)
    comp = []; seen = set()
    for p in pts:
        if p in seen: continue
        st = [p]; c = []; seen.add(p)
        while st:
            u = st.pop(); c.append(u)
            for v in adj[u]:
                if v not in seen: seen.add(v); st.append(v)
        comp.append(c)
    keep = set(max(comp, key=len))
    nodes = sorted(keep); arcs = [a for a in arcs if a[0] in keep and a[1] in keep]
    nid = {p: i for i, p in enumerate(nodes)}
    terminals = rng.sample(nodes, nsinks + 1)
    src, sinks = terminals[0], terminals[1:]
    dem = [rng.randint(*demand) for _ in sinks]
    D = sum(dem)
    length = [math.dist(u, v) for u, v in arcs]

    def ang(a, b):
        (u, v), (_, w) = a, b
        d1 = (v[0] - u[0], v[1] - u[1]); d2 = (w[0] - v[0], w[1] - v[1])
        c = (d1[0] * d2[0] + d1[1] * d2[1]) / (math.hypot(*d1) * math.hypot(*d2))
        return math.degrees(math.acos(max(-1, min(1, c))))
    out = {p: [] for p in nodes}
    for i, (u, v) in enumerate(arcs): out[u].append(i)
    rev = {(u, v): i for i, (u, v) in enumerate(arcs)}
    N = []
    for i, (u, v) in enumerate(arcs):
        nb = [rev[(v, u)]]
        for j in out[v]:
            if arcs[j][1] != u and ang(arcs[i], arcs[j]) >= max_turn - 1e-9:
                nb.append(j)
        N.append(nb)
    return dict(nodes=nodes, nid=nid, arcs=arcs, length=length, src=src, sinks=sinks, dem=dem, D=D, N=N,
                fix_scale=fix_scale, flow_scale=flow_scale, conflicts=conflicts)


def write_lp(inst, path, name):
    """Write CPLEX-LP format (readable by Gurobi, HiGHS, CoinMpsIO via conversion)."""
    A = inst['arcs']; L = inst['length']; nid = inst['nid']; D = inst['D']
    lines = [f'\\ {name}', 'Minimize', ' obj:']
    terms = []
    for i in range(len(A)):
        if inst['fix_scale']: terms.append(f'+ {inst["fix_scale"] * L[i]:.6f} y{i}')
        if inst['flow_scale']: terms.append(f'+ {inst["flow_scale"] * L[i]:.6f} f{i}')
    for k in range(0, len(terms), 8): lines.append('  ' + ' '.join(terms[k:k + 8]))
    lines.append('Subject To')
    inn = {p: [] for p in inst['nodes']}; outa = {p: [] for p in inst['nodes']}
    for i, (u, v) in enumerate(A): outa[u].append(i); inn[v].append(i)
    sink_d = dict(zip(inst['sinks'], inst['dem']))
    for p in inst['nodes']:
        rhs = D if p == inst['src'] else (-sink_d[p] if p in sink_d else 0)
        expr = ' '.join([f'+ f{i}' for i in outa[p]] + [f'- f{i}' for i in inn[p]])
        lines.append(f' n{nid[p]}: {expr} = {rhs}')
    for i in range(len(A)):
        lines.append(f' l{i}: y{i} - {1.0 / D:.10f} f{i} >= 0')
    for i, nb in enumerate(inst['N']):
        if inst['conflicts'] == 'aggregated':
            k = len(nb)
            lines.append(f' c{i}: {k} y{i} ' + ' '.join(f'+ y{j}' for j in nb) + f' <= {k}')
        else:
            for j in nb:
                if j > i or i not in inst['N'][j]:
                    lines.append(f' c{i}_{j}: y{i} + y{j} <= 1')
    lines.append('Bounds')
    lines.append('Binaries')
    for k in range(0, len(A), 20): lines.append(' ' + ' '.join(f'y{i}' for i in range(k, min(k + 20, len(A)))))
    lines.append('End')
    open(path, 'w').write('\n'.join(lines) + '\n')


PRESETS = {
    'tinui': dict(moves='king', fix_scale=0.5, flow_scale=0.5, demand=(5, 30)),
    'tavua': dict(moves='king', fix_scale=1.0, flow_scale=0.0, demand=(1, 10)),
    'siret': dict(moves='king+knight', fix_scale=1.0, flow_scale=0.0, demand=(1, 4)),
}

if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('out'); ap.add_argument('--preset', default='tinui', choices=PRESETS)
    ap.add_argument('--W', type=int, default=10); ap.add_argument('--H', type=int, default=10)
    ap.add_argument('--holes', type=float, default=0.0); ap.add_argument('--sinks', type=int, default=4)
    ap.add_argument('--max_turn', type=float, default=90.0)
    ap.add_argument('--conflicts', default='aggregated', choices=['aggregated', 'pairwise'])
    ap.add_argument('--seed', type=int, default=0)
    a = ap.parse_args()
    kw = dict(PRESETS[a.preset])
    inst = build(a.W, a.H, holes=a.holes, nsinks=a.sinks, max_turn=a.max_turn, conflicts=a.conflicts, seed=a.seed, **kw)
    write_lp(inst, a.out, a.out)
    print(f'{a.out}: nodes={len(inst["nodes"])} arcs={len(inst["arcs"])} D={inst["D"]} vars={2*len(inst["arcs"])}')
