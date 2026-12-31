"""Independent checks on invented histories only. Python 3.11 with requirements.txt.
Inputs: generated fixtures. No clinical database. Output: test status on the console.
"""
import importlib
from collections import defaultdict
import math
import csv
from pathlib import Path

from synthetic import candidates
from clinical_text_rule import timeaudit

grid = importlib.import_module('02_grid')


def require(ok):
    if not ok:
        raise ValueError('Synthetic test failed')


def direct(rows, policy):
    """Loop over patients and starts without using the grid selector."""
    blocks = defaultdict(list)
    for x in rows:
        if x.exact or x.within:
            blocks[x.id, x.ab].append(x)
    eligible = defaultdict(list)
    for values in blocks.values():
        allowed = [x for x in values if policy == 'P' or not x.block]
        if not allowed:
            continue
        best = min(allowed, key=lambda x: (x.ct > x.ab, x.cd, x.ct, x.mid))
        if not best.block and best.et == best.et:
            eligible[best.pid].append(best)
    result = {}
    for group in eligible.values():
        chosen = min(group, key=lambda x: (x.intime, x.id, x.si2, x.ab, x.ct, x.et))
        if chosen.ok and chosen.et < chosen.end24:
            result[chosen.id] = chosen
    return result


def run():
    d = candidates()
    d['block'] = d.category.isin(['MRSA SCREEN', 'Staph aureus swab'])
    d['after'] = d.ct > d.ab
    selected = []
    differences = []
    for policy in ['F', 'P']:
        choices = direct(d.itertuples(index=False), policy)
        ranked = d[d.exact | d.within].sort_values(['id','ab','after','cd','ct','mid'])
        actual = grid.score(ranked, policy)
        require({k:v.mid for k,v in choices.items()} == actual.mid.to_dict())
        day = [x.y for x in choices.values() if x.day]
        expanded = [x.y for x in choices.values() if x.day or x.prior]
        differences.append(sum(expanded)/len(expanded) - sum(day)/len(day))
        selected.append({x.id for x in choices.values() if not x.day and x.prior})
    left, right = selected
    require(bool(left & right) and bool(left - right) and bool(right - left))
    with Path(__file__).with_name('synthetic_reference.csv').open(encoding='utf-8', newline='') as src:
        expected = {r['term']:float(r['estimate']) for r in csv.DictReader(src)}
    for term, value in zip(['Dpre','Dpost','J'], differences + [differences[0]-differences[1]]):
        require(math.isclose(value, expected[term], abs_tol=1e-12, rel_tol=0))
    # Handwritten examples for software behavior only. No extracts from notes.
    for cue, key in [('No pneumonia.', 'negative'), ('History of UTI.', 'historical'),
                     ('Possible UTI.', 'uncertain'), ('Pneumonia on admission.', 'early'),
                     ('Cefazolin prophylaxis.', 'ppx'), ('Post-op pneumonia.', 'post')]:
        flags = timeaudit('HPI: ' + cue + '\nHospital course: No UTI.')
        require(flags['hx_' + key] and flags['hc_negative'] and not flags['hc_signal'])
    print('PASS selected specimen identities, mortality changes and six invented text cases')


if __name__ == '__main__':
    run()
