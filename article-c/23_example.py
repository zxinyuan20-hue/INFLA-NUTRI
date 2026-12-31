"""Data-free, Python 3.11 standard library demonstration. No files, network or database required.
Permitted input is a constructed list of eligible, already time-linked ordered candidates.
All stays are synthetic, no identifiers or dates. SOFA and landmark are assumed eligible here.
Run with python 23_example.py or python 23_example.py --project-log in the project.
"""
from fractions import Fraction as Q
from itertools import product
from pathlib import Path
import sys,logging
def winner(ordered,policy):
    # 1 = screened category, 0 = other. One ordered list per prescription start.
    if policy=='P':
        return 0 if ordered and not ordered[0] else None
    if policy=='F':
        return next((j for j,x in enumerate(ordered) if not x),None)
    if policy=='refill':
        items=list(enumerate(ordered))
        while items and items[0][1]:
            items.pop(0)
        return items[0][0] if items else None
    raise ValueError('unknown rule')
def example(policy):
    # (successive ICU stays of one synthetic person)
    # Each stay is (list of starts, day-1 lab, hours to prior qualifying lab, death).
    persons=[
        [([[0]],1,None,1)],
        [([[0]],1,None,0)],
        [([[0]],0,5,0)],
        [([[1,0]],0,18,0)],
        [([[1,0]],1,None,0),([[0]],0,16,1)],
        [([[1],[0]],1,None,0)]]
    cohort=[]
    for person in persons:
        for starts,day,lag,y in person:
            if any(winner(s,policy) is not None for s in starts):
                cohort.append((day,lag,y))
                break
    def risk(h):
        selected=[y for day,lag,y in cohort if day or lag and lag<=h]
        return Q(sum(selected),len(selected))
    return [risk(h) for h in (0,12,24)]
def main():
    checked=0
    for n in range(12):
        for seq in product((0,1),repeat=n):
            f,p=winner(seq,'F'),winner(seq,'P')
            assert winner(seq,'refill')==f
            assert (f!=p)==bool(n and seq[0] and not all(seq))
            checked+=1
    assert checked==4095
    f,p=example('F'),example('P')
    assert f==example('refill')==[Q(1,4),Q(1,5),Q(1,6)]
    assert p==[Q(1,3),Q(1,4),Q(2,5)]
    j=(f[2]-f[0])-(p[2]-p[0])
    assert j==Q(-3,20)
    info=f'Synthetic tests only | {checked} ordered lists | F={f} | P={p} | J={j} | PASS'
    print(info)
    if '--project-log' in sys.argv:
        d=Path(__file__).resolve().parent/'outputs'/'logs';d.mkdir(exist_ok=True,parents=True)
        logging.basicConfig(filename=d/'23_example.log',level=logging.INFO);logging.info(info)
if __name__=='__main__': main()
