"""Measure the held-out D3 colour using already cached images or a local table."""
import hashlib
import sys
import numpy as np
import pandas as pd
from sampling import ROOT, ID, BLUE, RED, RELEASES, d3_metadata, d3_ratio, convolve, raw, models


def photometry():
    # Import the original analysis as a module. No calls to its acquisition functions.
    from photometry import measure
    src = ROOT.parent/'binary'
    stars = pd.read_csv(ROOT.parent/'colour'/'targets.csv',dtype={'id':str}).set_index('id')
    visits = pd.read_csv(src/'selection.csv').query('det==3').copy()
    visits['id'] = ID
    manifest = pd.read_csv(src/'manifest.csv').set_index('key')
    records = []
    for r in visits.itertuples():
        path = src/'scratch'/(r.key+'.fits')
        assert hashlib.sha256(path.read_bytes()).hexdigest()==manifest.loc[r.key,'sha256']
        records.append(measure(r,stars.loc[ID]))
    t = pd.DataFrame(records)
    # A complete rejection at the initial pixel mask leaves no fitted columns.
    for col in ['core','scatter','dx','dy','mJy']:
        if col not in t:
            t[col] = np.nan
    alt = pd.read_csv(src/'fits.csv').set_index('key')
    for col in ['accepted','star_mJy','core']:
        t['alt_'+col] = t.key.map(alt[col])
    assert np.max(abs(t.wave-t.key.map(alt.wave)))<1.e-6
    t['strict'] = t.accepted&(t.core>.97)&(t.scatter<2)&(t.dx.abs()<.3)&(t.dy.abs()<.3)
    t['group'] = np.select([t.wave.between(*BLUE),t.wave.between(*RED)],['blue','red'],'outside')
    t.to_csv(ROOT/'d3_photometry.csv',index=False,float_format='%.12g')


def score():
    t = pd.read_csv(ROOT/'d3_photometry.csv',dtype={'id':str})
    print(t.groupby(['group','release'])[['accepted','strict','alt_accepted']].sum())
    print('Smallest retained fraction:',t.loc[t.retained.idxmin(),['key','wave','group','retained']].to_dict())
    q = t[t.group!='outside'].copy().reset_index(drop=True)
    p = d3_metadata()
    assert q.key.to_list()==p.key.to_list() and np.max(abs(q.bandwidth-p.bandwidth))<1.e-6
    print(q[['key','release','wave','mJy','core','scatter','accepted','strict','alt_star_mJy','alt_accepted']].round(5).to_string(index=False))
    frozen = pd.read_csv(ROOT/'predictions.csv').set_index(['name','release'])
    predictions = {}
    for r in models().itertuples():
        y,coverage = convolve(raw(r.name),q)
        y[coverage<.8] = np.nan
        predictions[r.name] = y
        for rel in RELEASES:
            assert np.isclose(d3_ratio(q,y,rel)[0],frozen.loc[(r.name,rel),'d3'],atol=2.e-6,equal_nan=True)
    records,rescore = [],[]
    for fit,accepted,flux in [('primary','accepted','mJy'),('strict','strict','mJy'),
                              ('wide','alt_accepted','alt_star_mJy')]:
        sel = q[accepted].to_numpy()
        f = q[flux].where(sel).to_numpy()
        for rel in RELEASES:
            metric,blue,red = d3_ratio(q,f,rel)
            omit = []
            for i in np.flatnonzero(sel&(q.release==rel).to_numpy()):
                v = f.copy()
                v[i] = np.nan
                m = d3_ratio(q,v,rel)[0]
                if np.isfinite(m):
                    omit.append(m)
            records.append(dict(fit=fit,release=rel,blue=blue,red=red,d3=metric,
                                drop_min=min(omit,default=np.nan),drop_max=max(omit,default=np.nan)))
            if not np.isfinite(metric):
                continue
            for name,pred in predictions.items():
                val = d3_ratio(q,np.where(sel,pred,np.nan),rel)[0]
                rescore.append(dict(fit=fit,release=rel,name=name,d3=val,residual=metric-val))
    scores = pd.DataFrame(records)
    print(scores.round(6).to_string(index=False))
    scores.to_csv(ROOT/'d3_test.csv',index=False,float_format='%.10g')
    if rescore:
        pd.DataFrame(rescore).to_csv(ROOT/'d3_rescore.csv',index=False,float_format='%.10g')


if __name__=='__main__':
    if '--images' in sys.argv:
        photometry()
    score()
