"""Invented specimen candidates at the SQL/Python boundary. Python 3.11, pandas, NumPy.
No files, connections, clinical records or fitted parameters. Called by 02_grid.py.
The fixed design exercises both paths, repeat stays, missing linkage and timed ties.
"""
from datetime import datetime, timedelta

import numpy as np
import pandas as pd

SEED = 902741
N_PERSONS = 640


def candidates():
    rng = np.random.default_rng(SEED)
    rows = []
    for pid in range(1, N_PERSONS + 1):
        # A previous day-only stay on one path can change who enters on the other.
        for repeat in range(1 + int(pid % 4 == 0)):
            start = datetime(2100, 1, 1) + timedelta(days=50 * repeat)
            stay = 2 * pid + repeat
            lab = int(rng.integers(4))
            day, prior = lab in (1, 3), lab in (2, 3)
            # Do not generate a later stay after a death in the first one.
            y = int(rng.random() < .23 and (repeat or pid % 4 != 0))
            op = bool(rng.integers(2))
            ok = bool(rng.random() > .04)
            for slot in range(1 + int(pid % 7 == 0)):
                ab = start + timedelta(hours=4 + 11 * slot)
                screen = ('Staph aureus swab' if pid % 3 == 0 else 'MRSA SCREEN')
                ordinary = 'URINE' if pid % 2 else 'BLOOD CULTURE'
                pattern = int(rng.integers(7))
                alternatives = [
                    [(-7, ordinary)], [(-10, screen), (-2, ordinary)],
                    [(-3, screen)], [(-2, screen), (-2, ordinary)],
                    [(-8, ordinary), (1, screen)], [(-6, screen), (1, ordinary)],
                    [(-9, 'MRSA SCREEN'), (-4, 'Staph aureus swab'), (2, ordinary)],
                ][pattern]
                for pos, (offset, category) in enumerate(alternatives):
                    ct = ab + timedelta(hours=offset)
                    linkage = int(rng.integers(8))
                    et = start + timedelta(hours=int(rng.integers(2, 27)))
                    rows.append(dict(id=stay, ab=ab, ct=ct, cd=ct.date(),
                        mid=len(rows) + 1, category=category, si2=min(ab, ct),
                        exact=linkage >= 2, within=linkage >= 1, op=op,
                        et=et if rng.random() > .06 else pd.NaT, pid=pid,
                        intime=start, y=y, day=day, prior=prior,
                        end24=start + timedelta(hours=24), ok=ok))
    d = pd.DataFrame(rows)
    assert not d.duplicated(['id', 'ab', 'mid']).any()
    return d
