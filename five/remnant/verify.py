"""Offline cross-checks from archived scan means. No study imports or downloads."""
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
PROJECT = HERE.parents[1]
LABELS = ['early_even', 'early_odd', 'late_even', 'late_odd']


def close(x, y):
    np.testing.assert_allclose(x, y, rtol=0, atol=1e-10)


def cell(visit):
    return int(visit >= 12)*2 + int(visit % 2)


def solve(group, order=2):
    # Independent normal equations for the nominal fit, checked for conditioning.
    theta = group.theta.to_numpy()
    design = np.array([np.ones(len(group)), np.cos(theta), np.sin(theta),
                       np.cos(2*theta), np.sin(2*theta)])[:2*order+1]
    weight = group.w.to_numpy()
    gram = (design*weight) @ design.T
    assert np.linalg.cond(gram) <= 100
    b = np.linalg.solve(gram, design @ (weight*group.y.to_numpy()))
    assert b[0] > 0
    return (b[1]+1j*b[2])/b[0]


def check_target(scans):
    archived = pd.read_csv(HERE/'coefficients.csv.gz')
    for order in (1, 2):
        fits = pd.Series({v:solve(g, order) for v,g in scans.groupby('visit')})
        a = archived[archived.order==order]
        target = a[a.star==0].set_index('visit').loc[fits.index]
        close(fits, target.cosine+1j*target.sine)
        by_cell = fits.groupby(cell).mean()
        controls = a[a.star!=0].pivot(index='star', columns='visit', values='cosine').T
        grouped = controls.groupby(cell)
        eligible = grouped.count().min(axis=0) >= 3
        means = grouped.mean().T.loc[eligible]
        field = means.min(axis=1)
        assert len(field) == 230 and field.max() < by_cell.to_numpy().real.min()
        saved = pd.read_csv(HERE/f'cells_{order}.csv', index_col='star')
        close(saved.loc[0], by_cell.to_numpy().real)
        close(saved.loc[means.index], means)
        published = pd.read_csv(HERE/'scores.csv').query('order == @order').set_index('term')
        for label, component in [('cosine', np.real), ('sine', np.imag), ('opposite', lambda z:-np.real(z))]:
            values = component(by_cell.to_numpy())
            close(values, published.loc[label,LABELS].to_numpy(dtype=float))
            close(values.min(), published.loc[label,'minimum'])
        assert published.loc['cosine','controls']==len(field)
        assert published.loc['cosine','as_high']==0 and published.loc['cosine','passes']
        omits = pd.read_csv(HERE/'omit.csv').query('order == @order').set_index('omit')
        for v in fits.index:
            low = fits.drop(v).groupby(cell).mean().to_numpy().real.min()
            close(low, omits.loc[v,'minimum'])
            assert low > field.max()
        print(f'Order {order} group means (%)', np.round(100*by_cell.to_numpy().real, 6))
        print(f'Best of 230 controls {100*field.max():.6f}%, '
              f'worst visit deletion {100*omits.minimum.min():.6f}%')

    # Descriptive checks after seeing the four-group result.
    for title, part in [('Early',fits[fits.index<12]), ('Late',fits[fits.index>=12])]:
        z = part.mean()
        print(f'{title} angle {np.angle(z, deg=True):+.3f} deg, '
              f'positive visits {(part.to_numpy().real>0).sum()}/{len(part)}')
    trials = []
    for v, group in scans.groupby('visit'):
        for index in group.index:
            left = fits.copy()
            left.loc[v] = solve(group.drop(index))
            minimum = left.groupby(cell).mean().to_numpy().real.min()
            trials.append((minimum,group.loc[index,'scan_id']))
    value, name = min(trials)
    assert len(trials) == 289 and value > field.max()
    print(f'Worst of 289 single-scan deletions {100*value:.6f}% after omitting {name}')


def check_calibration(scans, clock):
    # Treat archived field medians as inputs. Refit all paired draws by QR.
    table = pd.read_csv(HERE/'calibration.csv')
    visits = pd.read_csv(HERE/'by_visit.csv')
    scales = pd.read_csv(HERE/'scales.csv')
    assert (scales.n_all == scales.n_even+scales.n_odd).all()
    joined = scans.merge(scales, on=['visit','scan_id'], validate='one_to_one')
    assert len(joined)==289
    draws = pd.read_csv(PROJECT/'epoch/rv.csv.gz').query('converged and enough_scans')
    assert len(draws)==3996
    period = draws.period.to_numpy()[:,None]
    offset = clock.epoch-draws.epoch.to_numpy()[:,None]
    reference = draws.combined_W2.to_numpy()[:,None]
    for row in table.itertuples():
        mode = row.method.removeprefix('mask_')
        sample = joined if mode=='raw' else joined[joined['n_'+mode] >= 10]
        expected = visits[visits.method==row.method].set_index('visit')
        assert len(sample)==row.scans and len(expected)==row.visits==21
        values = [[] for _ in LABELS]
        for v,g in sample.groupby('visit'):
            assert len(g)==expected.loc[v,'scans'] and len(g)>=8
            f = g[mode].to_numpy() if row.method in ('even','odd','all') else np.ones(len(g))
            close(solve(g.assign(y=g.y/f, w=g.w*f**2)).real, expected.loc[v,'cosine'])
            phase = g.phase.to_numpy()
            turns = (g.mjd.to_numpy()-(clock.epoch-2400000.5))/clock.period
            elapsed = (phase+np.floor(turns-phase+.5))*clock.period
            x = 2*np.pi*(((elapsed+offset)/period-reference) % 1)
            w = np.sqrt(g.w.to_numpy())
            m = np.stack([np.ones_like(x),np.cos(x),np.sin(x),np.cos(2*x),np.sin(2*x)],axis=2)
            q,r = np.linalg.qr(m*(w*f)[None,:,None])
            assert np.linalg.cond(r).max() <= 10
            b = np.linalg.solve(r, q.transpose(0,2,1) @ (w*g.y.to_numpy())[:,None])
            assert np.all(b[:,0,0]>0)
            values[cell(v)].append(b[:,1,0]/b[:,0,0])
        means = expected.cosine.groupby(cell).mean().to_numpy()
        close(means, [getattr(row,k) for k in LABELS])
        close(row.minimum, means.min())
        low = np.min([np.mean(group, axis=0) for group in values], axis=0)
        close(np.quantile(low,[.025,.975]),[row.q025,row.q975])
        assert len(low)==row.valid and np.sum(low>0)==row.positive
        print(f'{row.method}: {len(sample)} scans, minimum {100*means.min():.6f}%, '
              f'{row.positive}/{row.valid} positive clock draws')


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Run without -O')
    clock, = pd.read_csv(PROJECT/'epoch/fits.csv').query(
        "mode=='joint' and band=='rv' and not elliptic").itertuples()
    data = pd.read_csv(PROJECT/'floor/target.csv').sort_values('mjd')
    data['visit'] = (data.mjd.diff()>10).cumsum()
    data['theta'] = 2*np.pi*(data.phase-clock.combined_W2)
    late = data[data.visit>=2]
    assert len(late)==289 and late.visit.nunique()==21
    check_target(late)
    check_calibration(late, clock)
