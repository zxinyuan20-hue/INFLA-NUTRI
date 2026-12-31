"""Selection and inference after preprocessing. Python 3.11, pinned requirements.
Default input: synthetic.candidates(). Optional SQL requires explicit --clinical.
Local outputs: seven summary tables and logs. Never distribute clinical output.
Seeds: 281203, 281418, 281204. See README for reference and grid inference.
"""
import argparse, logging, os, sys, traceback
from contextlib import closing
from pathlib import Path
import numpy as np
import pandas as pd
from threadpoolctl import threadpool_limits
threadpool_limits(limits=1)
root = Path(__file__).resolve().parent
sqlfile = root / '02_grid.sql'
def note(s):print(s,flush=True);logging.info(s)
def safe(t,e,b):note(str(t.__name__)+str([(r.name,r.lineno) for r in traceback.extract_tb(b)]))
sys.excepthook=safe
seed=281204
def get():
 if not clinical:
  from synthetic import candidates
  return candidates()
 import psycopg2
 with closing(psycopg2.connect(dbname=os.environ.get('PGDATABASE','mimiciv'),options='-c default_transaction_read_only=on -c timezone=Asia/Shanghai')) as c,c.cursor() as t:
  t.execute('set local enable_nestloop=off')
  t.execute(sqlfile.read_text(encoding='utf-8-sig'))
  d=pd.DataFrame.from_records(t.fetchall(),columns=[z.name for z in t.description])
  assert not d.duplicated(['id','ab','mid']).any()
  return d
def score(z,flag):
 f=z if flag=='P' else z.loc[~z.block]
 f=f.drop_duplicates(['id','ab'])
 f=f.loc[~f.block&f.et.notna()].sort_values(['pid','intime','id','si2','ab','ct','et']).drop_duplicates('pid')
 f=f.loc[f.ok&(f.et<f.end24)]
 return f.set_index('id')
def primary(f,p):
 # One record per person per path. Unique joint outcome/eligibility vectors
 # are a lossless compression for the paired, patient-level bootstrap.
 union=np.union1d(f.pid,p.pid)
 v=np.zeros((len(union),2,6),dtype=np.int32)
 for j,x in enumerate([f,p]):
  u=x.day;z=x.day|x.prior
  v[np.searchsorted(union,x.pid),j,:]=np.array([np.ones(len(x)),u,x.y*u,z,x.y*z,z&~u]).T
 vals,counts=np.unique(v.reshape(len(union),-1),axis=0,return_counts=True)
 draws=np.random.default_rng(281203).multinomial(len(union),counts/len(union),size=10000)
 def metrics(x):
  y=x.reshape(-1,2,6)
  df=y[:,:,4]/y[:,:,3]-y[:,:,2]/y[:,:,1]
  g=y[:,:,5]/y[:,:,0]
  return np.column_stack([df,df[:,0]-df[:,1],g[:,0]-g[:,1]])
 baseline=metrics(counts@vals)[0]
 se=metrics(draws@vals)
 ci=np.quantile(se,[.025,.975],axis=0)
 pd.DataFrame(dict(term=['DF','DP','J','G'],estimate=baseline,lo=ci[0],hi=ci[1])).to_csv(T/'paired.csv',index=False,float_format='%.12g')
def frozen_boot(f,p):
 # Mirror the original block ordering so the same seed produces the same Monte Carlo percentiles.
 union=np.union1d(f.pid,p.pid);N=len(union)
 a,b=[v[~v.day&v.prior] for v in (f,p)]
 groups=[f[f.day],p[p.day]]
 for x in [a.loc[a.index.intersection(b.index)],a.loc[a.index.difference(b.index)],b.loc[b.index.difference(a.index)]]:
  u=x.category.eq('URINE')
  for mask in [x.op&u,x.op&~u,~x.op]:groups.append(x[mask])
 records=np.zeros((N,11,2),int)
 for i,x in enumerate(groups):
  idx=np.searchsorted(union,x.pid);records[idx,i,0]=1;records[idx,i,1]=x.y
 def samples(a,seed0):
  val,n=np.unique(a.reshape(N,-1),axis=0,return_counts=True)
  return (np.random.default_rng(seed0).multinomial(N,n/N,size=10000)@val).reshape((-1,)+a.shape[1:])
 draws=samples(records,281203)
 def calc(r):
  def rate(t):return t[:,1]/t[:,0]
  a,b=r[:,0],r[:,1];sh=r[:,2:5].sum(1)
  df=rate(a+sh+r[:,5:8].sum(1))-rate(a);dp=rate(b+sh+r[:,8:].sum(1))-rate(b)
  return df-dp
 j=calc(draws)
 from importlib import import_module
 import_module("04_reference").export(records.sum(axis=0), draws, j, T)
 z=np.zeros((N,2,2,3),int)
 for i,x in enumerate([f,p]):
  idx=np.searchsorted(union,x.pid);z[idx,i,x.op.astype(int)]=np.column_stack([np.ones(len(x)),x.day,~x.day&x.prior])
 def mix(a):
  n=a[:,:,:,0];rates=a[:,:,:,2]/n;w=n/n.sum(axis=2,keepdims=True)
  comp=((w[:,0]-w[:,1])*rates.mean(axis=1)).sum(axis=1)
  within=((rates[:,0]-rates[:,1])*w.mean(axis=1)).sum(axis=1)
  return comp+within,comp,within
 ms=mix(samples(z,281418))
 points=[calc(records.sum(0,keepdims=True))[0]]+[r[0] for r in mix(z.sum(0,keepdims=True))]
 res=[]
 for name,val,dist in zip(['J','G','composition','within'],points,[j,*ms]):res.append([name,val,*np.quantile(dist,[.025,.975])])
 pd.DataFrame(res,columns=['term','estimate','lo','hi']).to_csv(T/'reference_bootstrap.csv',index=False,float_format='%.12g')
def main():
 note('Start')
 d=get();note('candidates %d'%len(d));pids=np.unique(d.pid)
 d['after']=d.ct>d.ab;d['gap']=(d.ct-d.ab).abs()
 rules={'early':['after','cd','ct','mid'],'latest_before':['after','gap','ct','mid'],'nearest':['gap','after','ct','mid'],'non_screen_tie':['after','cd','ct','block','mid']}
 def delta(z):
  def risk(a):
   k=a.y.mean();v=np.zeros(len(pids));v[np.searchsorted(pids,a.pid)]=(a.y.to_numpy()-k)/len(a)
   return k,v
  e,i=risk(z[z.day|z.prior]);a,j=risk(z[z.day]);return e-a,i-j
 rows=[];states=[];vv=[];sets={};profiles=[]
 for label,filters in [('both',['MRSA SCREEN','Staph aureus swab']),('MRSA_only',['MRSA SCREEN']),('Staph_only',['Staph aureus swab'])]:
  d['block']=d.category.isin(filters)
  for key,x in [('episode',d[d.exact|d.within]),('exact',d[d.exact]),('permissive',d)]:
   for k,order in rules.items():
    g=x.sort_values(['id','ab']+order)
    tag=key+'_'+k
    f,p=[score(g,flag) for flag in ['F','P']]
    a=f.loc[~f.day&f.prior];b=p.loc[~p.day&p.prior]
    ex=a.index.difference(b.index);sh=a.index.intersection(b.index);rev=b.index.difference(a.index)
    if not rows:
     base=ex;refF=a;refP=b;primary(f,p);frozen_boot(f,p)
    sets[label,tag]=set(ex)
    u,i=delta(f);v,j=delta(p);gap=u-v
    vv.append(i-j)
    rows.append(dict(dictionary=label,rule=tag,F=len(f),P=len(p),F_add=len(a),P_add=len(b),exclusive=len(ex),shared=len(sh),reverse=len(rev),J=gap,G=len(a)/len(f)-len(b)/len(p),D_F=u,D_P=v))
    state=dict(dictionary=label,rule=tag,remain=len(base.intersection(ex)),now_shared=len(base.intersection(sh)),now_P_only=len(base.intersection(rev)),neither=len(base.difference(a.index.union(b.index))),new_F_only=len(ex.difference(base)),F_preserved=len(base.intersection(a.index)),F_add_Jaccard=len(refF.index.intersection(a.index))/len(refF.index.union(a.index)),P_add_Jaccard=len(refP.index.intersection(b.index))/len(refP.index.union(b.index)))
    assert sum(state[n] for n in ('remain','now_shared','now_P_only','neither'))==len(base)
    states.append(state)
  note('done '+label)
 for label in ['both','MRSA_only','Staph_only']:
  for name,keys in [('all',list(rules)),('no_tie',list(rules)[:3]),('no_nearest',[k for k in rules if k!='nearest']),('no_latest',[k for k in rules if k!='latest_before']),('early_only',['early'])]:
   for lc in ['all','episode','exact','permissive']:
    groups=[z for (lab,rule),z in sets.items() if lab==label and rule.split('_',1)[1] in keys and (lc=='all' or rule.split('_')[0]==lc)]
    ref=sets[label,'episode_early']
    it=set.intersection(*groups)
    profiles.append(dict(dictionary=label,rank_set=name,link=lc,specs=len(groups),nunion=len(set.union(*groups)),intersection=len(it),kept_in_own_default=len(it&ref),kept_in_main=len(it&set(base))))
 mat=np.stack(vv);out=pd.DataFrame(rows);out['se']=np.linalg.norm(mat,axis=1)
 def joint(V):
  K=V@V.T;sd=np.sqrt(K.diagonal())
  sim=np.random.default_rng(seed).multivariate_normal(np.zeros(len(V)),K,size=50000,method='eigh')
  return np.quantile(np.max(abs(sim)/np.where(sd>1e-14,sd,1),axis=1),.95)*sd
 w=joint(mat);out['sim36_lo']=out.J-w;out['sim36_hi']=out.J+w
 diff=[]
 for i,label in [(12,'MRSA_only'),(24,'Staph_only')]:
  for j in range(12):
   delta0=out.J[i+j]-out.J[j];se=np.linalg.norm(mat[i+j]-mat[j])
   diff.append(dict(dictionary=label,rule=rows[j]['rule'],change=delta0,lo=delta0-1.96*se,hi=delta0+1.96*se))
 change=pd.DataFrame(diff);bnd=joint(mat[12:]-np.tile(mat[:12],(2,1)));change['sim24_lo']=change.change-bnd;change['sim24_hi']=change.change+bnd
 for nm,r in [('grid36',out),('role_transitions',states),('grid_subsets',profiles),('dictionary_change',change)]:
  pd.DataFrame(r).to_csv(T/(nm+'.csv'),index=False,float_format='%.12g')
 note('PASS 36 specifications')

if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--clinical', action='store_true', help='Run SQL only on an authorized local database')
    parser.add_argument('--output', type=Path, help='New directory for this run')
    args = parser.parse_args()
    clinical = args.clinical
    if clinical and args.output is None:
        parser.error('Set --output to a new private directory outside this checkout')
    D = (args.output or root / 'outputs' / 'synthetic').resolve()
    if clinical and any((d / '.git').exists() or d == root for d in [D, *D.parents]):
        parser.error('Choose a protected destination outside any code checkout')
    if D.exists():
        parser.error('Output already exists. Use a new --output directory.')
    D.mkdir(parents=True, mode=0o700)
    T = D / 'tables'
    T.mkdir()
    (D / 'logs').mkdir()
    logging.basicConfig(filename=D / 'logs' / '02_grid.log', level=logging.INFO,
                        format='%(asctime)s %(message)s')
    note('Restricted analysis' if clinical else 'Synthetic exercise only')
    main()
