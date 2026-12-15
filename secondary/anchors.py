"""Explore how the assumed stellar continuum changes with G, J or H normalization."""
import sys
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from stellar import reference, ROOT, ID
from spx_score import scatter, control, extract


def build():
    names, d, field = reference()
    stars = d.set_index('GaiaEDR3').loc[names.id.astype('int64')].copy()
    stars.index = names.id.to_numpy()
    assert np.allclose(stars.Ksmag,names.Ksmag.to_numpy(dtype=float))
    rows = []
    for band in ['G','J','H','Ks']:
        col = band+'mag'
        q = field if band!='H' else field[field.e_Hmag.between(.001,.06)]
        def features(x):
            absolute = x[col]+5.*np.log10(x.Plx)-10.
            return np.column_stack([x.bp_rp/.08,absolute/.35])
        tree = cKDTree(features(q))
        idx = tree.query(features(stars),k=250)[1]
        for star,j in zip(stars.index,idx):
            g = q.iloc[j]
            colour = (g[col]-g.W2mag).to_numpy()
            mag = stars.loc[star,col]
            expected = mag-np.median(colour)
            rows.append(dict(id=star,band=band,mag=mag,median_colour=np.median(colour),
                             scatter_colour=scatter(colour),predicted_w2=expected))
    frame = pd.DataFrame(rows)
    frame.to_csv(ROOT/'anchor_stars.csv',index=False,float_format='%.10g')


def score():
    stars = pd.read_csv(ROOT/'anchor_stars.csv',dtype={'id':str})
    mags = stars.pivot(index='id',columns='band',values='predicted_w2')
    mags['GJH'] = mags[['G','J','H']].median(axis=1)
    data = control.data()
    b = pd.read_csv(ROOT/'photometry.csv',dtype={'id':str})
    rows,loo = [],[]
    for det in [5,6]:
        for band in mags.columns:
            w = mags[band]
            v = control.pool(data,det)
            v['mJy'] = v.flux*10**(.4*(v.id.map(w)-w[ID]))
            ref = control.spectrum(v,det)
            controls = []
            for name,g in v.groupby('id'):
                other = control.spectrum(v[v.id!=name],det)
                t = control.within(g,det)
                controls.append(np.median(t.mJy/other(t.wave)))
                loo.append(dict(id=name,band=band,det=det,n=len(t),ratio=controls[-1]))
            for release in ['dr1','qr3']:
                t = extract(b,det,release,'primary')
                if len(t)<control.MINIMUM:
                    continue
                score = np.median(t.flux/ref(t.wave))
                rows.append(dict(band=band,release=release,det=det,n=len(t),predicted_w2=w[ID],
                                 ratio=score,loo_scatter=scatter(np.array(controls)),
                                 high_rank=1+int(np.sum(np.array(controls)>=score))))
    out = pd.DataFrame(rows)
    print(out.round(5).to_string(index=False))
    out.to_csv(ROOT/'anchors.csv',index=False,float_format='%.9g')
    pd.DataFrame(loo).to_csv(ROOT/'anchor_controls.csv',index=False,float_format='%.9g')


if __name__ == '__main__':
    if '--score' not in sys.argv:
        build()
    if '--build' not in sys.argv:
        score()
