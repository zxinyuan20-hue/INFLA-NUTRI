"""Check seven summary tables without a database. Python 3.11, NumPy and pandas.
Inputs: outputs/synthetic/tables or --output PATH/tables (pass PATH as the argument).
Output: local status log only. No resampling, record input or network access.
"""
import argparse
import importlib
import logging
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent
ARMS = ('both', 'MRSA_only', 'Staph_only')
LINKS = ('episode', 'exact', 'permissive')
RANKS = ('early', 'latest_before', 'nearest', 'non_screen_tie')


def check(condition, message):
    if not np.all(condition):
        raise ValueError(message)


def near(x, y):
    np.testing.assert_allclose(x, y, rtol=0, atol=1e-10, equal_nan=False)


def run(output):
    def load(name, count):
        df = pd.read_csv(output / 'tables' / (name + '.csv'))
        check(len(df) == count, name + ' row count')
        check(np.isfinite(df.select_dtypes('number')).all().all(), name + ' non-finite')
        return df

    grid = load('grid36', 36)
    roles = load('role_transitions', 36)
    changes = load('dictionary_change', 24)
    subsets = load('grid_subsets', 60)
    paired = load('paired', 4).set_index('term')
    ref = load('reference_bootstrap', 4).set_index('term')
    m = importlib.import_module('04_reference').read(
        output / 'tables' / 'reference_mortality.csv')
    expected = [(lab, link + '_' + rank) for lab in ARMS for link in LINKS for rank in RANKS]
    for df, keys in ((grid, expected), (roles, expected), (changes, expected[12:])):
        check(list(zip(df.dictionary, df.rule)) == keys, 'specification order')
    check(len(subsets.drop_duplicates(['dictionary', 'rank_set', 'link'])) == 60, 'subsets')
    check(subsets.intersection <= subsets.nunion, 'intersection cannot exceed union')
    check(subsets.kept_in_main <= subsets.intersection, 'invalid intersection')
    near(grid.J, grid.D_F - grid.D_P)
    near(grid.G, grid.F_add / grid.F - grid.P_add / grid.P)
    near(grid.F_add, grid.exclusive + grid.shared)
    near(grid.P_add, grid.reverse + grid.shared)
    near(grid.exclusive, roles.remain + roles.new_F_only)
    near(roles.remain + roles.now_shared + roles.now_P_only + roles.neither,
         grid.exclusive.iloc[0])
    check((grid.sim36_lo <= grid.J) & (grid.J <= grid.sim36_hi), '36 intervals')
    near(changes.change, grid.J.to_numpy()[12:] - np.tile(grid.J.to_numpy()[:12], 2))
    check((changes.sim24_lo <= changes.change) & (changes.change <= changes.sim24_hi),
          '24 intervals')
    for term in ('J', 'G'):
        near(ref.loc[term, 'estimate'], paired.loc[term, 'estimate'])
        near(ref.loc[term, 'estimate'], grid.loc[0, term])
    near(ref.loc['G', 'estimate'], ref.loc[['composition','within'], 'estimate'].sum())
    for col, short, long in [('D_F','DF','Dpre'), ('D_P','DP','Dpost'), ('J','J','J')]:
        near(grid.loc[0, col], paired.loc[short, 'estimate'])
        near(grid.loc[0, col], m.loc[long, 'estimate'])
    near(m.loc['J', ['lo','hi']].astype(float), ref.loc['J', ['lo','hi']].astype(float))
    for df in [ref, paired]:
        check(df.lo <= df.hi, 'invalid percentile limits')
    msg = 'PASS seven tables, group identities, 36 specifications and 24 paired contrasts'
    print(msg)
    logging.info(msg)


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--output', type=Path, default=ROOT / 'outputs' / 'synthetic')
    path = parser.parse_args().output
    if not (path / 'tables').is_dir():
        parser.error('Run 02_grid.py first or select its output directory.')
    (path / 'logs').mkdir(exist_ok=True)
    logging.basicConfig(filename=path / 'logs' / '03_check.log', level=logging.INFO)
    run(path)
