"""Synthetic extension only. Run python scripts/44_extension.py. See requirements.txt."""
from pathlib import Path
import numpy as np,pandas as pd,logging,itertools
from scipy.optimize import linprog
from scipy.stats import rankdata
from importlib import import_module
base=import_module('38_simulation')
O=Path(__file__).resolve().parents[1]/'outputs';T=O/'simulation'
T.mkdir(exist_ok=True,parents=True)
log=logging.getLogger('extension');log.setLevel(logging.INFO);log.addHandler(logging.FileHandler(O/'logs/44_extension.log',mode='w'))
B=500;SEED=261218
def lp(g,s,k,blocks,counts):
    # Generic linear relaxation with disjoint count constraints.
    v=np.diff(rankdata(s,axis=0),axis=1).ravel()
    c=v[g=='D'].sum();a=v[g=='A'];p=sum(g=='D')+k
    A=np.stack([blocks==j for j in counts]).astype(float)
    ends=[]
    for sign in (1,-1):
        sol=linprog(sign*a,A_eq=A,b_eq=list(counts.values()),bounds=(0,1),method='highs')
        assert sol.success and np.max(abs(sol.x-sol.x.round()))<1e-8
        ends.append((c+sign*sol.fun)/(p*(len(g)-p)))
    return np.array(ends)
def run():
    rng=np.random.default_rng(SEED);rows=[];errors=[]
    for n,rate,law,rho,effect,hetero in itertools.product([200,2000],[.05,.25],['t3','skew5'],[0.,.9],[0,1],[0,1]):
        cfg=[n,rate,law,rho,effect,hetero];d=int(n*rate);m=n//5;k=m//2
        g=np.array(list('D'*d+'A'*m+'R'*(n-d-m)));b=np.arange(m)%2
        counts={0:3*k//4,1:k//4}
        for rep in range(B):
            z=rng.normal(size=(n,2));z[:,1]=rho*z[:,0]+np.sqrt(1-rho*rho)*z[:,1]
            if law=='t3':z/=np.sqrt(rng.chisquare(3,(n,1))/3)
            else:z=np.exp(.7*z)-1
            z[:d]+=[.6,.6+.35*effect]
            z[d:d+m,1]+=.2*effect
            h=hetero*(1-2*b)*.5
            z[d:d+m]+=np.column_stack([-h,h])
            if law=='skew5':z=np.digitize(z,[-.5,0,.5,1.5])
            w=base.limits(g,z)
            l,u,_,_,sl,su=w[k]
            q=base.quota(g,z,b,counts)
            lo=w[m//4:3*m//4+1,0].min();hi=w[m//4:3*m//4+1,1].max()
            endpoints=np.array([[sl,su],[lo,hi],[l,u],q])
            assert sl<=l<=q[0]<=q[1]<=u<=su and lo<=l and hi>=u
            width=endpoints[:,1]-endpoints[:,0]
            fixed=(endpoints.prod(axis=1)>0).astype(int)
            rows.append(cfg+[rep,*width,*fixed,width[0]-width[2],width[1]-width[2],width[2]-width[3],fixed[2]-fixed[0],fixed[2]-fixed[1],fixed[3]-fixed[2]])
            if rep<2:
                for mode,block,ct,goal in [('count',b*0,{0:k},[l,u]),('quota',b,counts,q)]:
                    err=max(abs(lp(g,z,k,block,ct)-goal));assert err<1e-11
                    errors.append(cfg+[rep,mode,err])
        log.info('%s completed',cfg)
    keys='n rate law rho effect hetero'.split()
    names='sep_width range_width shared_width quota_width sep_sign range_sign shared_sign quota_sign excess count_cost quota_gain missed count_loss quota_extra'.split()
    df=pd.DataFrame(rows,columns=keys+['rep']+names)
    df.to_csv(T/'extended_replicates.csv',index=False)
    pd.DataFrame(errors,columns=keys+['rep','method','absolute_error']).to_csv(T/'lp.csv',index=False)
    def save(cols,path):
        by=df.groupby(cols)[names]
        assert by.size().eq(B).all()
        out=by.mean().join((by.std()/np.sqrt(B)).add_prefix('se_'))
        out.to_csv(T/path)
    save(keys,'extended.csv')
    log.info('rows %d lp %d',len(rows),len(errors))
if __name__=='__main__':run()
