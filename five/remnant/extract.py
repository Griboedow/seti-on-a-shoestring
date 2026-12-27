"""Re-estimate both W2 harmonics using original coverage and refreshed IRSA rows."""
from pathlib import Path
import sys
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
OLD = HERE.parents[1] / 'floor'
sys.path.insert(0, str(OLD))
import retrieve
import measure
import match


def fit(g, order):
    phi = (g.phase.to_numpy() - measure.A.combined_W2) * (2*np.pi)
    design = np.column_stack([np.ones(len(g))] + [
        fn(k*phi) for k in range(1, order+1) for fn in (np.cos, np.sin)])
    w = np.sqrt(g.w.to_numpy())
    A = design * w[:, None]
    condition = np.linalg.cond(A)
    if condition > 10 or np.linalg.matrix_rank(A) != A.shape[1]:
        return
    y = g.y.to_numpy()
    b = np.linalg.lstsq(A, w*y, rcond=None)[0]
    if b[0] <= 0:
        return
    # Fit the injected exposures explicitly. A linear estimator should recover
    # the exact added coefficient in this fixed-mask experiment.
    pulse = np.array([.005, .01, .02, .057])
    add = np.column_stack([np.cos(phi)[:,None]*pulse, .01*np.cos(2*phi)])
    trial = np.linalg.lstsq(A, w[:,None]*(y[:,None] + b[0]*add), rcond=None)[0]
    delta = trial[1]/trial[0] - b[1]/b[0]
    np.testing.assert_allclose(delta[:-1], pulse, rtol=0, atol=1e-12)
    if order == 2:
        assert abs(delta[-1]) < 1e-12
    return dict(order=order, condition=condition, mean=b[0], cosine=b[1]/b[0],
                sine=b[2]/b[0], leakage=delta[-1])


def reference(scans):
    """Field-only medians at exactly the scan IDs of the target."""
    late = scans[scans.visit >= 2]
    keys = ['visit', 'scan_id']
    table = late.loc[late.star == 0, keys].copy()
    field = late[late.star != 0].merge(pd.read_csv(OLD / 'fits.csv')[['star','visit','mean']],
                                        on=['star','visit'], validate='many_to_one')
    assert not field.duplicated(keys + ['star']).any()
    field['ratio'] = field.y / field['mean']
    for name, group in [('all', field), ('even', field[field.star%2==0]),
                        ('odd', field[field.star%2==1])]:
        factors = group.groupby(keys).ratio.agg(['median','size']).rename(
            columns={'median':name, 'size':'n_'+name})
        table = table.merge(factors, how='left', on=keys, validate='one_to_one')
    table.to_csv(HERE / 'scales.csv', index=False, float_format='%.12g')


def main():
    scratch = HERE / 'scratch'
    scratch.mkdir(exist_ok=True)
    retrieve.SCR = measure.SCR = scratch
    # Regenerate download metadata locally. Query keys and row counts must agree.
    retrieve.save = lambda d, name: d.to_csv(scratch / name, index=False, float_format='%.14g')
    retrieve.run(folder=scratch)
    local = pd.read_csv(scratch / 'files.csv')
    old = pd.read_csv(OLD / 'files.csv')
    pd.testing.assert_frame_equal(local[old.columns].drop(columns='sha256'), old.drop(columns='sha256'))
    pd.testing.assert_frame_equal(pd.read_csv(scratch / 'controls.csv'), pd.read_csv(OLD / 'controls.csv'),
                                  rtol=1e-10, atol=1e-10)
    measure.ROOT = scratch
    scans = match.assign(measure.data(folder=scratch))
    reference(scans)
    rows = []
    for (star, visit), group in scans[scans.visit >= 2].groupby(['star','visit']):
        for order in (1, 2):
            row = fit(group, order)
            if row:
                rows.append(dict(star=int(star), visit=int(visit), n=len(group), **row))
    out = pd.DataFrame(rows)
    out.to_csv(HERE/'coefficients.csv.gz', index=False, float_format='%.12g',
               compression={'method':'gzip', 'mtime':0})
    print('Accepted fits by order', out.groupby('order').size().to_dict())


if __name__ == '__main__':
    main()
