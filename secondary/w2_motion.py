"""Use the field residuals to test W2 centroids for stationary blended light."""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.spatial.distance import cdist

ROOT = Path(__file__).resolve().parent
ID = '6790307118467895040'


def load():
    a = pd.read_csv(ROOT / 'w2_stars.csv', dtype={'Source': str}).set_index('name')
    offset = pd.read_csv(ROOT / 'w2_offsets.csv')
    err = np.stack([offset.pivot(index='name', columns='epoch', values=field).loc[a.index].to_numpy()
                    for field in ['east_mas', 'north_mas']], axis=-1)
    v = pd.read_csv(ROOT / 'independent_epochs.csv').query('objid == 4361 and band == 2').sort_values('epoch')
    k = np.flatnonzero(a.Source == ID).item()
    assert np.max(abs(err[k] - v[['east','north']].to_numpy()*1000.)) < .1
    sky = a[['ra','dec']].to_numpy() * [np.cos(np.radians(a.iloc[k].dec)),1.]
    return a, err, v, k, sky


def reference(err, sky, k, count):
    distance = cdist(sky, sky)
    np.fill_diagonal(distance, np.inf)
    distance[:, k] = np.inf
    return np.array([err[i] - np.median(err[np.argsort(d)[:count]], axis=0)
                    for i, d in enumerate(distance)])


def project(err, template, sign, free):
    # Average the two scan directions equally and allow a free difference.
    # With a free zero point, only the change in the relative centroid is used.
    basis = (sign - .5)[:,None]
    if free:
        basis = np.column_stack([basis, np.ones(len(sign))])
    m = np.eye(len(sign)) - basis @ np.linalg.pinv(basis)
    f = m @ template
    return (err * f).sum(axis=(-2,-1)) / (f*f).sum()


def run():
    a, err, v, k, sky = load()
    motion = v[['exp_ra', 'exp_dec']].to_numpy()
    scale = np.array([np.cos(np.radians(a.iloc[k].dec)), 1.]) * 3.6e6
    old = pd.read_csv(ROOT.parent / 'companion' / 'positions.csv').iloc[0]
    x = ([old.ra_deg, old.dec_deg] - motion) * scale
    n = ([319.1132085, -28.50019381] - motion) * scale
    # The PSF-weighted centroid of a nearby faint source has a reduced first-order
    # response under constant pixel variance, even with no other fitted neighbour.
    projectors = {'old': x, 'orthogonal': x[:,::-1]*[1., -1.], 'best_2010': x-[500.,500.]}
    for beam in [6.4, 7.8]:
        sig = beam * 1000 / np.sqrt(8.*np.log(2.))
        projectors['near_' + str(beam)] = n * np.exp(-np.sum(n**2, axis=1) / (4*sig**2))[:,None]
    spectra = pd.read_csv(ROOT.parent / 'companion' / 'thermal.csv').query('star_K == 3400')
    rows, detail = [], []
    for count in [17, 7, len(a)-2]:
        residual = reference(err, sky, k, count)
        for label, h in projectors.items():
            for free in [False, True]:
                if free and label.startswith('near'):
                    continue
                p = project(residual, h, v.forward.to_numpy(dtype=float), free)
                comp = np.delete(p, k)
                rec = dict(test=label, local_controls=count, free_offset=free, n=len(comp), beta=p[k],
                       median=np.median(comp), p05=np.quantile(comp,.05), p95=np.quantile(comp,.95),
                       max=np.max(comp), min=np.min(comp), higher=(comp>=p[k]).sum())
                # Empirical sensitivity conditional on each of the measured field residuals.
                for temp in [400, 500, 600, 800, 1000, 1200]:
                    add = spectra[spectra.extra_K == temp].w2_fraction.item()
                    rec['le_' + str(temp)] = int(np.sum(comp + add <= p[k]))
                rows.append(rec)
                if count == 17:
                    detail.append(pd.DataFrame(dict(name=a.index, is_b=np.arange(len(a))==k,
                                                  test=label, free_offset=free, beta=p)))
    g = pd.DataFrame(rows)
    g.to_csv(ROOT / 'w2_motion.csv', index=False, float_format='%.9g')
    pd.concat(detail).to_csv(ROOT / 'w2_leave_out.csv', index=False, float_format='%.9g')
    print(g.round(4).to_string(index=False))


if __name__ == '__main__':
    run()
