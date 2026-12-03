import sys,collections,numpy as np
sys.path.insert(0,sys.path[0]); from mpsload import load
for p in sys.argv[1:]:
    d=load(p); A=d['A']; n,m=d['n'],d['m']
    isint=d['isint']; binv=isint&(d['lb']==0)&(d['ub']==1)
    print('=====',p.split('/')[-1], f'rows={m} cols={n} nnz={A.nnz} bin={binv.sum()} genint={(isint&~binv).sum()} cont={(~isint).sum()} sense={d["sense"]}')
    eq=(d['rl']==d['ru']); print(' eq rows',eq.sum(),' <= rows',((d['rl']<-1e20)&(d['ru']<1e20)).sum(),' >= rows',((d['rl']>-1e20)&(d['ru']>1e20)).sum(), ' ranged', ((d['rl']>-1e20)&(d['ru']<1e20)&~eq).sum())
    print(' coef values', collections.Counter(np.round(A.data,4)).most_common(8))
    print(' rhs values', collections.Counter(np.round(np.where(d['rl']>-1e20,d['rl'],d['ru']),3)).most_common(8))
    print(' obj nnz',(d['c']!=0).sum(),' obj vals',collections.Counter(np.round(d['c'],3)).most_common(6))
    print(' obj on: bin',(d['c'][binv]!=0).sum(),'cont',(d['c'][~isint]!=0).sum())
    print(' col bounds cont lb',collections.Counter(d['lb'][~isint]).most_common(3),'ub',collections.Counter(d['ub'][~isint]).most_common(3))
    if (isint&~binv).any(): print(' genint ub',collections.Counter(d['ub'][isint&~binv]).most_common(5))
    rl=np.diff(A.indptr); print(' row len',collections.Counter(rl).most_common(8))
    cl=np.diff(A.tocsc().indptr); print(' col len',collections.Counter(cl).most_common(8))
    # row classification
    cls=collections.Counter()
    for i in range(m):
        cols=A.indices[A.indptr[i]:A.indptr[i+1]]; v=A.data[A.indptr[i]:A.indptr[i+1]]
        nb=binv[cols].sum(); nc=(~isint[cols]).sum(); ni=len(cols)-nb-nc
        typ='eq' if eq[i] else ('le' if d['ru'][i]<1e20 else 'ge')
        allone=np.all(np.abs(v)==1)
        cls[(typ,f'b{min(nb,9) if nb<10 else "10+"}',f'c{min(nc,9) if nc<10 else "10+"}',f'i{ni}', 'pm1' if allone else 'gen')]+=1
    for k,v in cls.most_common(12): print('  ',k,v)
