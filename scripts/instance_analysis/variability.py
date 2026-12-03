import csv,sys,os,collections,numpy as np
from scipy.stats import mannwhitneyu
r=list(csv.reader(open(os.path.join(os.path.dirname(__file__), '../../results/saved/vpc-bb0bb.csv'))))
h=r[1]; ix={c:i for i,c in enumerate(h)}
def vec(x,c):
    s=x[ix[c]].strip(); 
    return np.array([float(t) for t in s.split(';')]) if s else None
rows=collections.defaultdict(list)
for x in r[2:]:
    R,V=vec(x,'ALL REF TIME'),vec(x,'ALL REF+V TIME')
    if R is None or V is None or len(R)!=7 or len(V)!=7: continue
    rows[x[0].replace('_presolved','')].append(dict(d=int(x[2]),R=R,V=V,gen=float(x[ix['VPC_GEN_TIME']]),gap=float(x[ix['VPC % GAP CLOSED']] or 0),exit=x[ix['ExitReason']]))
out=[]
for inst,L in rows.items():
    R=np.concatenate([l['R'] for l in L]).reshape(len(L),7).mean(0)  # same seeds -> average duplicate reruns
    if R.mean()<10: continue
    best=None
    for l in L:
        p=mannwhitneyu(l['R'],l['V'],alternative='greater',method='exact').pvalue
        l['p']=p
        l['ratio']=np.exp(np.log(l['R']).mean()-np.log(l['V']).mean())
        if best is None or p<best['p']: best=l
    out.append((inst,R,L,best))
import pickle; pickle.dump(out,open('var.pkl','wb'))
sel=sys.argv[1:]
for inst,R,L,best in out:
    if inst not in sel: continue
    print(f'== {inst}: no-cut times over 7 seeds: min {R.min():.1f} median {np.median(R):.1f} max {R.max():.1f}  (max/min = {R.max()/R.min():.1f}x)')
    for l in sorted(L,key=lambda l:l['d']):
        V=l['V']; print(f"   d={l['d']:>2} exit={l['exit']:<10} gap%={l['gap']:5.1f} gen={l['gen']:7.1f}s  VPC min {V.min():7.1f} med {np.median(V):7.1f} max {V.max():7.1f} | geo-mean speedup {l['ratio']:.2f} | MWU one-sided p={l['p']:.3f} | VPC median below no-cut min? {np.median(V)<l['R'].min()}")
