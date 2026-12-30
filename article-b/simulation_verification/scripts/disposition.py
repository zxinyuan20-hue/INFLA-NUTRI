"""Paired comparisons of two fixed rankings. See README.md for assumptions."""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import rankdata

def prepare(frame):
    required=['disposition','reference','candidate']
    if not set(required)<=set(frame):
        raise ValueError('Expected disposition, reference, candidate')
    if 'record_id' in frame and (frame.record_id.isna().any() or frame.record_id.duplicated().any()):
        raise ValueError('record_id must be unique and complete')
    if frame.disposition.isna().any() or set(frame.disposition)!=set('DAR'):
        raise ValueError('Use exactly D, A and R, each represented')
    s=frame[required[1:]].to_numpy(float)
    if not np.isfinite(s).all():
        raise ValueError('Both scores must be finite')
    return frame.disposition.to_numpy(),s

def summary(g,s):
    d,a,r=[g==k for k in 'DAR']
    def concord(x,y):
        sub=s[x|y]
        n=x.sum()
        return (rankdata(sub,axis=0)[x[x|y]].sum(0)-n*(n+1)/2)/(n*y.sum())
    pairs=np.stack([concord(d,r),concord(d,a),concord(a,r)])
    endpoints=np.stack([concord(d,a|r),concord(d|a,r)])
    x,y,z=pairs[:,1]-pairs[:,0]
    f=a.sum()/(a|r).sum()
    h=a.sum()/(d|a).sum()
    parts=np.array([(f-h)*x,-f*y,h*z])
    gaps=endpoints[:,1]-endpoints[:,0]
    if not np.allclose(parts.sum(),gaps[1]-gaps[0],atol=1e-12):
        raise ArithmeticError('Decomposition mismatch')
    return pd.Series([*endpoints.ravel(),*gaps,gaps[1]-gaps[0],*pairs.ravel(),*parts],
        index='ref_D test_D ref_C test_C gap_D gap_C change ref_DR test_DR ref_DA test_DA ref_AR test_AR part_DR part_DA part_AR'.split())

def bounds(g,s):
    # Shared event assignments. Each added case contributes one midrank difference.
    v=np.diff(rankdata(s,axis=0),axis=1).ravel()
    a=np.sort(v[g=='A'])
    k=np.arange(len(a)+1)
    n=(g=='D').sum()+k
    den=n*(len(g)-n)
    base=v[g=='D'].sum()
    return pd.DataFrame(dict(k=k,minimum=(base+np.r_[0,a.cumsum()])/den,
        expected=(base+k*a.mean())/den,maximum=(base+np.r_[0,a[::-1].cumsum()])/den))

def standardise(g,est,p):
    p=np.atleast_1d(np.asarray(p,float))
    if not (np.isfinite(p)&(p>=0)&(p<1)).all():
        raise ValueError('Departure share must be in [0,1)')
    d,a,r=np.array([(g==k).mean() for k in 'DAR'])
    w=np.column_stack([(1-p)/(1-a),p/a,(1-p)/(1-a)])
    f=p/(p+r*w[:,2])
    h=p/(p+d*w[:,0])
    x,y,z=[est['test_'+k]-est['ref_'+k] for k in ['DR','DA','AR']]
    D=(1-f)*x+f*y
    C=(1-h)*x+h*z
    return pd.DataFrame(dict(p=p,gap_D=D,gap_C=C,change=C-D,
        ess=len(g)/(w**2@[d,a,r]),max_weight=w.max(axis=1)))

def crossing(g,est,limit):
    lo,hi=standardise(g,est,[0,limit]).gap_C
    if np.isclose(lo,0,atol=1e-13) and np.isclose(hi,0,atol=1e-13):
        return 'flat',np.nan
    if abs(lo)<1e-13 or abs(hi)<1e-13:
        return 'boundary',np.nan
    if lo*hi>=0:
        return 'absent',np.nan
    t=(g=='D').sum()/(g!='A').sum()
    u=est.test_AR-est.ref_AR
    return ('up' if hi>lo else 'down'),-t*lo/(u-t*lo)

def run(frame,out,B=2000,seed=43,limit=.25):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    if not (0<limit<1 and B>=100):
        raise ValueError('Use a maximum share in (0,1) and at least 100 resamples')
    out=Path(out)
    out.mkdir(parents=True,exist_ok=True)
    g,s=prepare(frame)
    est=summary(g,s)
    b=bounds(g,s)
    p=np.linspace(0,limit,101)
    grid=standardise(g,est,p)
    rng=np.random.default_rng(seed)
    rep=[]
    counts=dict(up=0,down=0,absent=0,boundary=0,flat=0,missing_group=0)
    for _ in range(B):
        ix=rng.integers(len(g),size=len(g))
        if len(set(g[ix]))<3:
            counts['missing_group']+=1
            continue
        a=summary(g[ix],s[ix])
        rep.append(a)
        counts[crossing(g[ix],a,limit)[0]]+=1
    if len(rep)<.95*B:
        raise ValueError('More than 5% of resamples lack a group. Do not use these intervals.')
    q=pd.DataFrame(rep)
    stats=pd.DataFrame(dict(estimate=est,lo=q.quantile(.025),hi=q.quantile(.975)))
    stats.to_csv(out/'estimates.csv',index_label='term')
    b.to_csv(out/'bounds.csv',index=False)
    grid.to_csv(out/'standardised.csv',index=False)
    direction,root=crossing(g,est,limit)
    pd.DataFrame([dict(seed=seed,B=B,limit=limit,observed_direction=direction,observed_root=root,
        **{k:int((g==k).sum()) for k in 'DAR'},**counts)]).to_csv(out/'audit.csv',index=False)
    fig,(ax,bx)=plt.subplots(1,2,figsize=(9,4),layout='constrained')
    for a in (ax,bx):
        a.axhline(0,c='#82929c',ls='--',lw=1)
        a.spines[['top','right']].set_visible(False)
        a.set_ylabel('AUC gap (candidate minus reference)')
    ax.fill_between(b.k,b.minimum,b.maximum,color='#d4e7ef',label='Attainable range')
    ax.plot(b.k,b.expected,color='#135877',label='Uniform expectation')
    ax.set(title='A   Shared reclassification',xlabel='Additional events')
    bx.plot(p*100,grid.gap_D,label='Death',color='#135877')
    bx.plot(p*100,grid.gap_C,label='Composite',color='#b34822')
    bx.set(title='B   Composition weighting',xlabel='Departure share (%)')
    for a in (ax,bx):a.legend(frameon=False,fontsize=8)
    for ext in ['pdf','png']:fig.savefig(out/('comparison.'+ext),dpi=300)
    plt.close(fig)

