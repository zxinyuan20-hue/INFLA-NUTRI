"""Paired mortality analysis for Table 2, Figure 1 and Table S3. Python 3.11, NumPy and pandas.

02_grid.frozen_boot passes aggregate block totals and its 10,000 draws in memory.
Only summary statistics are written to <run directory>/tables/reference_mortality.csv.
Run 04_reference.py after 02_grid.py. Default comparison uses only a synthetic reference.
"""
from pathlib import Path
import argparse
import logging
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent
TERMS = {
    'Dpre': 'Table 2 / Filter first',
    'Dpost': 'Table 2 / Pick first',
    'exclusive_pre': 'Figure 1 and Table S3 / Filter first only',
    'shared_net': 'Figure 1 and Table S3 / Both pathways',
    'exclusive_post': 'Figure 1 and Table S3 / Pick first only',
    'J': 'Figure 1 / All additions',
    'pre_only_op_urine': 'Table S3 / Filter first only with cardiac marker and urine',
}
STATS = ['estimate', 'boot_se', 'lo', 'hi']
ARMS = ['F_component', 'P_component']
GROUPS = ['exclusive_pre', 'shared_net', 'exclusive_post', 'pre_only_op_urine']


def pathway_components(z):
    """Return the two pathway contributions in Table S3 before subtracting P from F."""
    f, p = z[0], z[1]
    shared, only_f, only_p = (z[i:i+3].sum(axis=0) for i in (2, 5, 8))
    f_n, p_n = (f + shared + only_f)[0], (p + shared + only_p)[0]

    def part(group, day, n):
        return (group[1] - (day[1] / day[0]) * group[0]) / n

    return {
        'exclusive_pre': [part(only_f, f, f_n), 0.0],
        'shared_net': [part(shared, f, f_n), part(shared, p, p_n)],
        'exclusive_post': [0.0, part(only_p, p, p_n)],
        'pre_only_op_urine': [part(z[5], f, f_n), 0.0],
    }


def estimate(z):
    """Compute all seven terms in proportions from (..., 11 blocks, 2 counts)."""
    if z.shape[-2:] != (11, 2):
        raise ValueError('Expected 11 stay and death count pairs')
    f, p = z[..., 0, :], z[..., 1, :]
    # Three strata per group in order: marker and urine, marker and other, no marker.
    shared = z[..., 2:5, :].sum(axis=-2)
    f_only = z[..., 5:8, :].sum(axis=-2)
    p_only = z[..., 8:11, :].sum(axis=-2)
    f_exp = f + shared + f_only
    p_exp = p + shared + p_only

    def risk(x):
        if np.any(x[..., 0] <= 0):
            raise ValueError('Empty mortality denominator')
        return x[..., 1] / x[..., 0]

    def component(group, day, expanded):
        return (group[..., 1] - risk(day) * group[..., 0]) / expanded[..., 0]

    df, dp = risk(f_exp) - risk(f), risk(p_exp) - risk(p)
    # Sum the individual stratum contributions in the original order.
    net = []
    for i in range(2, 11):
        block = z[..., i, :]
        cf = component(block, f, f_exp) if i < 8 else 0
        cp = component(block, p, p_exp) if i < 5 or i >= 8 else 0
        net.append(cf - cp)
    joint, only_f, only_p = sum(net[:3]), sum(net[3:6]), sum(net[6:])
    np.testing.assert_allclose(only_f + joint + only_p, df - dp, rtol=0, atol=1e-14)
    return dict(Dpre=df, Dpost=dp, exclusive_pre=only_f, shared_net=joint,
                exclusive_post=only_p, J=df - dp, pre_only_op_urine=net[3])


def export(totals, draws, reference_j, tables):
    """Reuse the paired draw matrix. No additional resampling."""
    if draws.shape != (10000, 11, 2):
        raise ValueError('Unexpected bootstrap dimensions')
    observed, sampled = estimate(totals), estimate(draws)
    np.testing.assert_allclose(sampled['J'], reference_j, rtol=0, atol=1e-14)
    rows = []
    arms = pathway_components(totals)
    for term, location in TERMS.items():
        values = sampled[term]
        lo, hi = np.quantile(values, [0.025, 0.975])
        rows.append([term, location, observed[term], np.std(values, ddof=1), lo, hi,
                     *arms.get(term, [np.nan, np.nan])])
    result = pd.DataFrame(rows, columns=['term', 'location', *STATS, *ARMS])
    result.to_csv(tables / 'reference_mortality.csv', index=False, float_format='%.12g')
    logging.info('Exported seven paired mortality estimates with reference intervals')


def read(path):
    data = pd.read_csv(path, index_col='term')
    if data.index.tolist() != list(TERMS) or data.location.to_dict() != TERMS:
        raise ValueError('Unexpected mortality term mapping')
    if not np.isfinite(data[STATS]).all().all() or (data.lo > data.hi).any():
        raise ValueError('Invalid bootstrap summary')
    if (data.boot_se < 0).any():
        raise ValueError('Invalid standard error')
    total = data.estimate['J']
    np.testing.assert_allclose(total, data.estimate['Dpre'] - data.estimate['Dpost'], atol=1e-12, rtol=0)
    parts = data.estimate[['exclusive_pre', 'shared_net', 'exclusive_post']]
    np.testing.assert_allclose(total, parts.sum(), atol=1e-12, rtol=0)
    split = data.loc[GROUPS]
    np.testing.assert_allclose(split.F_component - split.P_component, split.estimate, atol=1e-12, rtol=0)
    np.testing.assert_allclose(split.iloc[:3][ARMS].sum(), data.loc[['Dpre', 'Dpost'], 'estimate'], atol=1e-12, rtol=0)
    return data


def compare(derived, frozen):
    # Check the manuscript precision and the CSV proportions exported with 12 significant figures.
    for col in ['estimate', 'lo', 'hi']:
        for term in TERMS:
            if f'{100 * derived.loc[term, col]:+.3f}' != f'{100 * frozen.loc[term, col]:+.3f}':
                raise ValueError(f'Mismatch at manuscript precision for {term} {col}')
    np.testing.assert_allclose(derived[STATS], frozen[STATS], rtol=0, atol=1e-12)
    np.testing.assert_allclose(derived.loc[GROUPS, ARMS], frozen.loc[GROUPS, ARMS], rtol=0, atol=1e-12)



def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, help='Path to the local run directory')
    parser.add_argument('--compare', type=Path, help='An optional separately authorized reference CSV')
    args = parser.parse_args()
    base = args.output or ROOT / 'outputs' / 'synthetic'
    if not (base / 'tables' / 'reference_mortality.csv').is_file():
        parser.error('Run 02_grid.py first or specify --output')
    (base / 'logs').mkdir(exist_ok=True)
    logging.basicConfig(filename=base / 'logs' / '04_reference.log', level=logging.INFO)
    derived = read(base / 'tables' / 'reference_mortality.csv')
    if args.compare:
        compare(derived, read(args.compare))
        status = 'PASS local seven-term comparison'
    elif not args.output:
        compare(derived, read(ROOT / 'synthetic_reference.csv'))
        status = 'PASS seven synthetic estimates, standard errors, limits and pathway components'
    else:
        status = 'PASS internal seven-term identities only. No reference compared.'
    logging.info(status)
    print(status)


if __name__ == '__main__':
    main()
