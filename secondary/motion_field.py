"""Exploratory test of small variations against bright objects in the whole tile."""
import hashlib
import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord
from astropy.io import fits
from motion_data import ROOT, SCR, B


def build():
    meta = pd.read_csv(ROOT / 'epoch_inputs.csv')
    b = pd.read_csv(ROOT / 'independent_epochs.csv')
    b = b[(b.objid == B) & (b.band == 1) & (b.epoch == 0)].iloc[0]
    samples = []
    for r in meta.itertuples():
        path = SCR / r.file
        assert hashlib.sha256(path.read_bytes()).hexdigest() == r.sha256
        a = fits.getdata(path, 1)
        band, epoch = int(a['band'][0]), int(a['epoch'][0])
        allxy = SkyCoord(a['ra'], a['dec'], unit='deg')
        if not samples:
            assert band == 1 and epoch == 0
            idx = np.flatnonzero((a['flux'] > 12000) & (a['flux'] < 220000) & (a['primary'] == 1))
            names = a['unwise_detid'][idx]
            loc = allxy[idx]
            distance = loc.separation(SkyCoord(b.ra, b.dec, unit='deg')).arcsec
            assert (distance < .5).sum() == 1
            pair = loc[:, None].separation(allxy[a['flux'] > 120000][None, :]).arcsec
            ratio = a['flux'][a['flux'] > 120000][None, :] / a['flux'][idx, None]
            bg = np.max(np.where((pair > 25) & (pair < 75), ratio, 0), axis=1)
        pick, d, _ = loc.match_to_catalog_sky(allxy)
        match = a[pick]
        ok = ((d.arcsec < 2.5) & (match['fracflux'] > .97) & (match['qf'] > .95)
              & (match['flags_unwise'] == 0) & (match['flags_info'] == 0) & (match['nm'] >= 5))
        samples.append(pd.DataFrame(dict(name=names, epoch=epoch, band=band, ok=ok, distance=distance,
                          ra=match['ra'].astype(float), dec=match['dec'].astype(float),
                          neighbour_ratio=bg, **{c: match[c].astype(float) for c in
                          ['flux', 'fluxiso', 'fluxlbs', 'rchi2', 'sky', 'spread_model']})))
    raw = pd.concat(samples)
    df = raw[raw.name.isin(raw.groupby('name').ok.all().loc[lambda s: s].index)]
    df.to_csv(SCR / 'tile_stars.csv', index=False)
    return df


def compare(raw):
    a = raw.groupby('name')[['distance', 'neighbour_ratio']].first()
    b = a.index[a.distance < .5].item()
    for band in [1, 2]:
        sel = raw[raw.band == band]
        a['w' + str(band)] = sel.groupby('name').flux.median()
        a['chi' + str(band)] = sel.groupby('name').rchi2.median()
    a['w1_w2'] = -2.5*np.log10(a.w1 / a.w2)
    factor = np.max(np.abs(np.log2(a[['w1', 'w2']] / a.loc[b, ['w1', 'w2']])), axis=1)
    score, curves = [], []
    for selection, cut in [
            ('factor2', factor <= 1.),
            ('factor1.4', factor <= np.log2(1.4)),
            ('colour', (factor <= 1.25) & (np.abs(a.w1_w2 - a.loc[b, 'w1_w2']) <= .10)),
            ('bright_neighbour', (factor <= 1.6) & (a.neighbour_ratio > 3))]:
        ids = a.index[cut]
        if len(ids) < 4:
            print('Too few controls', selection, len(ids)-1)
            continue
        k = ids.get_loc(b)
        for field in ['flux', 'fluxiso', 'fluxlbs']:
            ans = a.loc[ids].copy()
            ans['selection'] = selection
            ans['field'] = field
            ans['is_b'] = ans.index == b
            light = []
            for band in [1, 2]:
                m = raw[raw.band == band].pivot(index='name', columns='epoch', values=field).loc[ids].to_numpy(copy=True)
                assert m.shape[1] == 16 and (m > 0).all()
                m /= np.median(m, axis=1)[:, None]
                # Each star uses the other controls. Never include B in their references.
                base = np.array([np.median(np.delete(m, list({i, k}), axis=0), axis=0)
                                 for i in range(len(m))])
                x = m / base
                x /= np.median(x, axis=1)[:, None]
                tag = '_w' + str(band)
                ans['change' + tag] = np.median(x[:, -4:], axis=1) / np.median(x[:, :2], axis=1) - 1.
                ans['min' + tag] = np.min(x, axis=1) - 1.
                ans['visit6' + tag] = x[:, 6] - 1.
                ans['rms' + tag] = np.mean((x - 1.)**2, axis=1)**.5
                for j in range(16):
                    c = np.delete(x[:, j], k)
                    curves.append(dict(selection=selection, field=field, band=band, epoch=j, b=x[k,j],
                              controls=len(c), p05=np.quantile(c,.05), p95=np.quantile(c,.95),
                              lower=(c<=x[k,j]).sum(), higher=(c>=x[k,j]).sum()))
                light.append(x)
            ans['least_joint'] = np.min(np.maximum(*light), axis=1) - 1.
            ans['corr'] = [np.corrcoef(u, v)[0,1] for u, v in zip(*light)]
            score.append(ans.reset_index())
            metrics = ['change_w1', 'change_w2', 'least_joint', 'corr']
            signs = np.array([1., 1., 1., -1.])
            ranks = ((ans[metrics] - ans.loc[b, metrics]) * signs <= 0).sum(axis=0)
            print(selection, len(ids), field, ranks.to_list(), np.round(ans.loc[b,metrics].to_numpy(float),4))
    pd.concat(score).to_csv(ROOT / 'tile_tests.csv', index=False, float_format='%.8g')
    pd.DataFrame(curves).to_csv(ROOT / 'tile_epochs.csv', index=False, float_format='%.8g')


if __name__ == '__main__':
    compare(build())
