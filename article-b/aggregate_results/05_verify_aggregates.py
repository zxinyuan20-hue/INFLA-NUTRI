"""Check the worked example and two label comparisons using aggregate CSVs.
Python 3.11 with pandas and numpy. Run from the aggregate_results directory.
Reads relative to this script. No simulation, refitting or private records needed.
Writes a short log under outputs/logs. The 14-estimate family is supplied as aggregate results.
"""
from pathlib import Path
import numpy as np,pandas as pd,logging
root=Path(__file__).resolve().parent
def load(item):return pd.read_csv(root/(item+'.csv'))
def check():
    q=load('audit/concordance').query("panel=='core'").set_index('model')[['DR','DA','AR']]
    g=load('panels/field').query("panel=='core'").iloc[0]
    f=g.A/(g.N-g.D)
    h=g.A/g.C
    labels=load('supporting/label')
    z=load('audit/training').set_index(['target','base'])
    for target,sample in labels.groupby('target'):
        t=sample.set_index('model')[['death','composite']]
        for ref in ['Demo','Phys']:
            a,b=t.loc['Both']-t.loc[ref]
            np.testing.assert_allclose([a,b,b-a],z.loc[(target,ref)].values,atol=1e-12,rtol=0)
            if target=='legacy':
                x,y,z1=q.loc['Combined']-q.loc[{'Demo':'Demographic','Phys':'Physiology'}[ref]]
                terms=np.array([(f-h)*x,-f*y,h*z1])
                np.testing.assert_allclose([a,b,b-a],[(1-f)*x+f*y,(1-h)*x+h*z1,terms.sum()],atol=1e-12,rtol=0)
                logging.info('Base %s, terms %s, change %.8f',ref,terms,b-a)
    t=load('audit/matched14')
    np.testing.assert_allclose(t.query("seed==261214")[['estimate','low','high']],load('supporting/rules')[['gap','low','high']],rtol=0,atol=1e-10)
    for seed,group in t.groupby('seed'):
        v=group.set_index('rule')
        assert len(group)==14 and v.loc['Composite','low']>0 and v.loc['Death','high']<0
    print('Aggregate identities verified.')
if __name__=='__main__':
    path=root/'outputs/logs';path.mkdir(parents=True,exist_ok=True)
    logging.basicConfig(filename=path/'05_verify_aggregates.log',level=logging.INFO)
    check()
