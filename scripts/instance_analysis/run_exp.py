"""Replicate the vpc-bb0bb Gurobi protocol on one generated instance.

1. Gurobi presolve the instance (as the saved experiments used Gurobi-presolved instances) -> pre.mps
2. Generate VPCs with the repo's vpc binary for each disjunction size, dumping cuts (VPC_CUT_FILE hook)
3. Gurobi B&B, 1 thread, presolve off, PreCrush=1, seeds 628*(k+1), k=0..6, without cuts and with VPCs
   added as user cuts at the first root MIPNODE callback (mirrors GurobiUserCutCallback in GurobiHelper.cpp)
Writes a JSON result.
"""
import sys, os, json, subprocess, time
import gurobipy as gp
from gurobipy import GRB

S = os.environ.get('WORKDIR', '.')
VPC = os.environ.get('VPC_BIN', os.path.join(os.path.dirname(__file__), '../../Release/vpc'))
inp, outdir = sys.argv[1], sys.argv[2]
DS = [int(x) for x in sys.argv[3].split(',')] if len(sys.argv) > 3 else [4, 16, 64]
TL = float(sys.argv[4]) if len(sys.argv) > 4 else 600
SEEDS = [628 * (k + 1) for k in range(7)]
os.makedirs(outdir, exist_ok=True)
name = os.path.basename(inp).rsplit('.', 1)[0]
env = gp.Env(empty=True); env.setParam('OutputFlag', 0); env.start()

m0 = gp.read(inp, env); m0.Params.Threads = 1
pre = m0.presolve(); pre_path = f'{outdir}/{name}_pre.mps'; pre.write(pre_path)


def read_cuts(path):
    cuts = []
    for line in open(path):
        t = line.split(); lb, ub, k = float(t[0]), float(t[1]), int(t[2])
        cuts.append((lb, ub, [(int(t[3 + 2 * i]), float(t[4 + 2 * i])) for i in range(k)]))
    return cuts


def lp_bound(cuts):
    m = gp.read(pre_path, env).relax(); v = m.getVars()
    for lb, ub, row in cuts:
        e = gp.LinExpr([c for _, c in row], [v[j] for j, _ in row])
        if lb > -1e20: m.addConstr(e >= lb)
        if ub < 1e20: m.addConstr(e <= ub)
    m.optimize(); return m.ObjVal


def bb(seed, cuts):
    m = gp.read(pre_path, env); v = m.getVars()
    m.Params.Threads = 1; m.Params.Seed = seed; m.Params.Presolve = 0; m.Params.PreCrush = 1; m.Params.TimeLimit = TL
    state = {'done': False}

    def cb(model, where):
        if where == GRB.Callback.MIPNODE and not state['done'] and cuts:
            if model.cbGet(GRB.Callback.MIPNODE_STATUS) == GRB.OPTIMAL and model.cbGet(GRB.Callback.MIPNODE_NODCNT) == 0:
                state['done'] = True
                for lb, ub, row in cuts:
                    e = gp.LinExpr([c for _, c in row], [v[j] for j, _ in row])
                    if lb > -1e20: model.cbCut(e >= lb)
                    if ub < 1e20: model.cbCut(e <= ub)
    m.optimize(cb if cuts else None)
    return dict(time=m.Runtime, nodes=m.NodeCount, obj=m.ObjVal if m.SolCount else None, bound=m.ObjBound, status=m.Status)


res = dict(instance=name, nvars=pre.NumVars, nrows=pre.NumConstrs, lp=lp_bound([]))
res['nocut'] = [bb(s, None) for s in SEEDS]
res['ip'] = min(r['obj'] for r in res['nocut'] if r['obj'] is not None)
res['vpc'] = {}
for d in DS:
    cf = f'{outdir}/{name}_d{d}.cuts'
    t0 = time.time()
    p = subprocess.run([VPC, '-f', pre_path, f'--disj_terms={d}', '--rounds=1', '--bb_runs=0', '--bb_mode=0',
                        '--use_all_ones=1', '--use_iter_bilinear=1', '--use_disj_lb=1', '--use_tight_points=0',
                        '--use_tight_rays=0', '--use_unit_vectors=0', '--gomory=-1', '-t', '3600'],
                       env=dict(os.environ, VPC_CUT_FILE=cf), capture_output=True, text=True)
    gen = time.time() - t0
    cuts = read_cuts(cf) if os.path.exists(cf) else []
    lpc = lp_bound(cuts) if cuts else res['lp']
    gap = 100 * (lpc - res['lp']) / (res['ip'] - res['lp']) if res['ip'] - res['lp'] > 1e-9 else 0.
    entry = dict(gen_time=gen, ncuts=len(cuts), lp_with_cuts=lpc, gap_closed=gap)
    entry['runs'] = [bb(s, cuts) for s in SEEDS] if cuts else None
    res['vpc'][d] = entry
json.dump(res, open(f'{outdir}/{name}.json', 'w'), indent=1)
print(name, 'done')
