import json, glob, sys, numpy as np
from scipy.stats import mannwhitneyu
rows = []
for f in sorted(glob.glob(sys.argv[1] + '/*.json')):
    r = json.load(open(f))
    R = np.array([x['time'] for x in r['nocut']])
    print(f"{r['instance']:24} vars={r['nvars']:5} LP={r['lp']:.2f} IP={r['ip']:.2f}  no-cut times: min {R.min():6.1f} med {np.median(R):6.1f} max {R.max():6.1f} (spread {R.max()/R.min():.1f}x)")
    ds = [d for d, e in r['vpc'].items() if e['runs']]
    for d, e in r['vpc'].items():
        if not e['runs']:
            print(f"    d={d:>2}: no cuts generated"); continue
        V = np.array([x['time'] for x in e['runs']])
        p = mannwhitneyu(R, V, alternative='greater', method='exact').pvalue
        gm = np.exp(np.log(np.maximum(R, .01)).mean() - np.log(np.maximum(V, .01)).mean())
        tot = np.exp(np.log(np.maximum(R, .01)).mean() - np.log(np.maximum(V + e['gen_time'], .01)).mean())
        print(f"    d={d:>2}: cuts={e['ncuts']:3} gap closed {e['gap_closed']:5.1f}%  gen {e['gen_time']:5.1f}s  VPC times med {np.median(V):6.1f} [{V.min():.1f},{V.max():.1f}]  B&B speedup {gm:4.2f}  incl. gen {tot:4.2f}  p={p:.3f} p_bonf={min(1,p*len(ds)):.3f}")
        rows.append((r['instance'], d, e['gap_closed'], gm, tot, p))
if rows:
    a = np.array([(g, s, t, p) for _, _, g, s, t, p in rows])
    print(f"\nconfigs: {len(rows)}  geo-mean B&B speedup over all (instance,d): {np.exp(np.log(a[:,1]).mean()):.3f}  incl. gen time: {np.exp(np.log(a[:,2]).mean()):.3f}")
    print(f"raw p<0.05: {(a[:,3]<0.05).sum()} (expected under null ~{0.05*len(rows):.1f})")
    from scipy.stats import spearmanr
    print('Spearman(gap closed, speedup):', spearmanr(a[:,0], a[:,1]))
