"""Synthetic verification of sign tests for count intervals. Requires numpy, scipy, pandas."""
from pathlib import Path
from importlib import import_module
import numpy as np,pandas as pd,logging
from scipy.stats import rankdata
sim=import_module('38_simulation')
O=Path(__file__).resolve().parents[1]/'outputs'
logger=logging.getLogger('count');logger.setLevel(logging.INFO);logger.addHandler(logging.FileHandler(O/'logs/45_count.log',mode='w'))
def extremes(g,s,l,u):
    v=np.diff(rankdata(s,axis=0),axis=1).ravel()
    a=np.sort(v[g=='A']);c=v[g=='D'].sum()
    if not 0<=l<=u<=len(a): raise ValueError('invalid range')
    left=min(u,max(l,int(sum(a<0))));right=min(u,max(l,int(sum(a>0))))
    return c+a[:left].sum(),c+a[::-1][:right].sum()
if __name__=='__main__':
    rng=np.random.default_rng(261219);rows=[]
    for m in range(1,9):
        g=np.array(list('DD'+'A'*m+'RRR'));tests=0
        for j in range(40):
            s=rng.normal(size=(len(g),2))
            if j%2:s=s.round()
            if j%10==0:s[:,1]=s[:,0]
            _,M,delta=sim.direct(g,s)
            for l in range(m+1):
                for u in range(l,m+1):
                    z=delta[(M.sum(1)>=l)&(M.sum(1)<=u)]
                    v,w=extremes(g,s,l,u)
                    assert (v>0)==(min(z)>1e-12) and (w<0)==(max(z)<-1e-12)
                    tests+=1
        rows.append([m,40,tests,0])
    pd.DataFrame(rows,columns=['eligible','samples','ranges','disagreements']).to_csv(O/'simulation/sign.csv',index=False)
    print(sum(r[2] for r in rows));logger.info('Passed %s',rows)
