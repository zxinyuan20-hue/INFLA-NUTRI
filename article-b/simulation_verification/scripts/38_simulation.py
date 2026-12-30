"""Synthetic only. Python + pinned requirements.txt. Run python 38_simulation.py from any directory.
Outputs: exhaustive numerical errors, scenario summaries and dataset-level aggregate metrics.
"""
from pathlib import Path
import logging,itertools as it
import numpy as np
import pandas as pd
from scipy.stats import rankdata
from disposition import bounds
O=Path(__file__).resolve().parents[1]/'outputs'
T=O/'simulation';T.mkdir(exist_ok=True,parents=True)
(O/'logs').mkdir(exist_ok=True)
logging.basicConfig(filename=O/'logs/38_simulation.log',level=logging.INFO,filemode='w')
SEED=261215;B=500

def limits(g,s):
    """Return sharp limits, moments and relaxed limits for all k. Columns reference, candidate."""
    r=rankdata(s,axis=0)
    a=r[g=='A'];m=len(a);k=np.arange(m+1);p=(g=='D').sum()+k
    den=p*(len(g)-p)
    v=a[:,1]-a[:,0];c=np.diff(r[g=='D'].sum(0))[0]
    def prefix(x):return np.r_[0,np.sort(x).cumsum()]
    lo=(c+prefix(v))/den;hi=(c-prefix(-v))/den
    sep_lo=(c+prefix(a[:,1])+prefix(-a[:,0]))/den
    sep_hi=(c-prefix(-a[:,1])-prefix(a[:,0]))/den
    var=k*(m-k)*v.var()/max(m-1,1)/den**2
    assert (lo>=sep_lo).all() and (hi<=sep_hi).all()
    return np.column_stack((lo,hi,(c+k*v.mean())/den,var,sep_lo,sep_hi))

def quota(g,s,blocks,counts):
    """Blocks label A rows in order. counts maps each block to its fixed number of events."""
    v=np.diff(rankdata(s,axis=0),axis=1).ravel()
    blocks=np.asarray(blocks)
    if len(blocks)!=sum(g=='A') or set(blocks)!=set(counts):raise ValueError('blocks')
    x=y=v[g=='D'].sum()
    for b,k in counts.items():
        z=np.sort(v[g=='A'][blocks==b])
        if not isinstance(k,(int,np.integer)) or not 0<=k<=len(z):raise ValueError('count')
        x+=z[:k].sum();y+=z[::-1][:k].sum()
    p=sum(g=='D')+sum(counts.values())
    return np.array([x,y])/(p*(len(g)-p))

def direct(g,s):
    # Independent event-control pair counts. No ranks or shared-bound formula.
    a=np.where(g=='A')[0];m=len(a)
    masks=(np.arange(2**m)[:,None]>>np.arange(m))%2
    e=np.tile(g=='D',(len(masks),1));e[:,a]=masks
    h=np.sign(s[:,None,:]-s[None,:,:])*.5+.5
    n=e.sum(1)
    auc=np.einsum('bi,ijc,bj->bc',e.astype(float),h,(~e).astype(float))/(n*(len(g)-n))[:,None]
    v=auc[:,1]-auc[:,0]
    rows=[]
    for k in range(m+1):
        f=masks.sum(1)==k;z=v[f];x,y=auc[f].T
        rows.append([min(z),max(z),z.mean(),z.var(),min(y)-max(x),max(y)-min(x)])
    return np.array(rows),masks,v

def exhaustive():
    rng=np.random.default_rng(SEED)
    orders=[t for t in it.product(range(4),repeat=4) if set(t)==set(range(max(t)+1))]
    assert len(orders)==75
    out=[]
    for name,N in [('all_weak_orders',5625),('random_small',300)]:
        errs=np.zeros(8);sets=cells=qnum=0
        for i in range(N):
            if name=='all_weak_orders':
                g=np.array(list('DAAR'));s=np.array([orders[i//75],orders[i%75]]).T
            else:
                g=np.array(list('D'*int(rng.integers(1,5))+'A'*(1+i%8)+'R'*int(rng.integers(1,5))))
                s=rng.normal(size=(len(g),2))
                if i%2:s=np.round(s)
                if i%7==0:s[:,1]=s[:,0]
                if i%11==0:s[:,0]=1
            x,masks,v=direct(g,s);sets+=len(v);cells+=len(x)
            err=np.max(abs(x-limits(g,s)),axis=0)
            ref=bounds(g,s)[['minimum','maximum','expected']].values
            e=np.max(abs(x[:,:3]-ref));qerr=0.
            if name=='random_small':
                blocks=np.arange(masks.shape[1])%2
                keys=np.stack([masks[:,blocks==b].sum(1) for b in np.unique(blocks)],1)
                for key in np.unique(keys,axis=0):
                    z=v[(keys==key).all(1)]
                    qerr=max(qerr,max(abs(quota(g,s,blocks,dict(zip(np.unique(blocks),key)))-[min(z),max(z)])));qnum+=1
            errs=np.maximum(errs,np.r_[err,e,qerr])
        assert errs.max()<1e-12
        out.append([name,N,sets,cells,qnum,*errs])
    df=pd.DataFrame(out,columns='design datasets assignments counts quota_cells lower upper mean variance separate_lower separate_upper released_code quota'.split())
    df.to_csv(T/'verification.csv',index=False);print(df.to_string(index=False),flush=True)

def monte_carlo(null=False):
    tag="equal_" if null else ""
    rng=np.random.default_rng(SEED+1+int(null));rows=[]
    for a,rho in it.product([40,120],[-.8,0.,.8,.98]):
        g=np.array(list('D'*80+'A'*a+'R'*(320-a)))
        for i in range(B):
            u,v=rng.normal(size=(2,400))
            s=np.column_stack((u,rho*u+np.sqrt(1-rho**2)*v))
            s[g=='D']+=[.6,.6 if null else 1.05];s[g=='A']+=[0,0 if null else .3]
            for rounded,z in enumerate([s,s.round()]):
                w=limits(g,z)
                for k in (a//4,a//2,3*a//4):
                    l,h,mu,var,sl,sh=w[k]
                    sharp=int(l>0 or h<0);relaxed=int(sl>0 or sh<0)
                    assert sharp>=relaxed
                    rows.append([a,rho,rounded,k,i,h-l,sh-sl,sh-sl-h+l,sharp,relaxed,sharp-relaxed])
    df=pd.DataFrame(rows,columns='a rho rounded k replicate shared separate excess sign_shared sign_separate missed'.split())
    df.to_csv(T/(tag+'replicates.csv'),index=False)
    by=df.groupby(['a','rho','rounded','k'])
    res=by.mean().drop(columns='replicate')
    res['mcse_excess']=by.excess.std()/np.sqrt(B)
    res['mcse_missed']=by.missed.std()/np.sqrt(B)
    assert len(res)==48 and by.size().eq(B).all()
    res.to_csv(T/(tag+'scenarios.csv'))
    print(res.reset_index().query('k==a/2').round(4).to_string(index=False))
if __name__=='__main__':
    exhaustive();monte_carlo();monte_carlo(True);logging.info('passed seeds %d %d %d B %d',SEED,SEED+1,SEED+2,B)
