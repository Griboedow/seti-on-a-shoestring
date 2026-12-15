"""Transfer the photospheric Ks-to-W2 normalization using a held-out GCNS field."""
from pathlib import Path
import gzip
import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord
from scipy.spatial import cKDTree
from spx_data import ID, ROOT


def gcns(name):
    p = ROOT.parent / 'twins' / 'data' / (name + '.tsv.gz')
    with gzip.open(p, 'rt', encoding='utf-8') as f:
        header = next(line for line in f if line.strip() and not line.startswith('#'))
        next(f)
        next(f)
        return pd.read_csv(f, names=header.rstrip().split('\t'), sep='\t', skipinitialspace=True,
                           comment='#', low_memory=False)


def target():
    a = pd.read_csv(ROOT.parent / 'companion' / 'astrometry.csv', dtype={'Source': str})
    a = a[a.Source == ID].iloc[0].to_dict()
    gaia = pd.read_csv(ROOT.parent / 'twins' / 'gaia.csv', dtype={'Source': str})
    tmass = pd.read_csv(ROOT.parent / 'twins' / 'tmass.csv', dtype={'id': str})
    phot = tmass[tmass.id == ID].iloc[0]
    return pd.Series(dict(id=ID, RA_ICRS=a['RA_ICRS'], DE_ICRS=a['DE_ICRS'], pmRA=a['pmRA'],
                          pmDE=a['pmDE'], Plx=a['Plx'], Jmag=phot.Jmag, Ksmag=phot.Kmag,
                          e_Ksmag=phot.e_Kmag, bp_rp=gaia.loc[gaia.Source == ID, 'BP-RP'].item(),
                          jk=phot.Jmag - phot.Kmag, mk=phot.Kmag + 5*np.log10(a['Plx']) - 10))


def reference():
    c = pd.read_csv(ROOT.parent / 'colour' / 'targets.csv', dtype={'id': str}).iloc[1:]
    names = pd.concat([target().to_frame().T, c], ignore_index=True)
    d = gcns('stars')
    s = gcns('systems')
    exclude = pd.concat([s.SourceID1, s.SourceID2, names.id.astype('int64')])
    d['bp_rp'] = d.BPmag - d.RPmag
    d['mk'] = d.Ksmag + 5*np.log10(d.Plx) - 10.
    d['kw2'] = d.Ksmag - d.W2mag
    d['jk'] = d.Jmag - d.Ksmag
    good = (~d.GaiaEDR3.isin(exclude) & (d.RUWE < 1.3) & (d.IPDfmp <= 1) & (d.WDprob < .1)
            & (d.GCNSprob > .9) & (d.Plx >= 10) & (d.Plx / d.e_Plx >= 20)
            & (d.RFBP > 25) & (d.RFRP > 25) & (d.RFG > 100)
            & d.bp_rp.between(2.15, 3.65) & d.mk.between(5.1, 8.8)
            & d.e_Ksmag.between(.001, .045) & d.W2mag.between(7.5, 12.5)
            & d.e_W2mag.between(.001, .05) & d.e_Jmag.between(.001, .05))
    f = d[good].copy()
    f = f[np.abs(SkyCoord(f.RA_ICRS, f.DE_ICRS, unit='deg').galactic.b.deg) > 15].copy()
    return names, d, f


def field_model():
    names, _, f = reference()
    print('Reference stars', len(f), flush=True)
    rows = []
    for dims, scales, tag in [
            (['bp_rp', 'mk'], [.08, .35], 'primary'),
            (['bp_rp', 'mk', 'jk'], [.08, .35, .065], 'with_jk'),
            (['bp_rp', 'mk', 'Ksmag'], [.08, .35, .65], 'with_apparent_K')]:
        tree = cKDTree(f[dims].to_numpy(dtype=float) / scales)
        _, index = tree.query(names[dims].to_numpy(dtype=float) / scales, k=400)
        for n in [100, 250, 400]:
            for star, jj in zip(names.itertuples(), index[:, :n]):
                u = f.iloc[jj]
                kw = u.kw2.median()
                rows.append(dict(id=star.id, kind=tag, count=n, bp_rp=star.bp_rp, mk=star.mk, k=star.Ksmag,
                                 jk=star.jk, expected_kw2=kw, bp_rp_bias=u.bp_rp.median() - star.bp_rp,
                                 mk_bias=u.mk.median() - star.mk, kw2_mad=1.4826 * np.median(abs(u.kw2 - kw))))
    a = pd.DataFrame(rows)
    a.to_csv(ROOT / 'stellar.csv', index=False, float_format='%.9g')
    for (tag, count), z in a.groupby(['kind', 'count']):
        dt = z.iloc[0].expected_kw2 - z.iloc[1:].expected_kw2.median()
        print(tag, count, round(z.iloc[0].expected_kw2, 4), round(dt, 4), round(10**(.4*dt), 4))


if __name__ == '__main__':
    field_model()
