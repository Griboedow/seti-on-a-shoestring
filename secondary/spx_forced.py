"""Fit signed, WCS-anchored fluxes without any selection on flux or centroid."""
import json
import sys
import numpy as np
import pandas as pd
from spx_fit import stamp, refit, common
from spx_score import control, stars, model, scatter, GRID
from spx_data import ROOT, SCR, ID, file_for
from stellar import target

CACHE = SCR / 'forced'
CACHE.mkdir(exist_ok=True)


def fixed(xy,kernel,data,noise,shift):
    result = refit(xy,kernel,data,noise,shift)
    m = np.stack([common.response(xy,shift,kernel),np.ones(len(data)),*xy],axis=1)
    f = m/noise[:,None]
    resid = (data-m @ result[2:])/noise
    return result[2], np.sqrt(np.linalg.pinv(f.T@f)[0,0]), scatter(resid)


def fit_one(r, star, field):
    p = CACHE / (r.key + '.json')
    if p.exists():
        return json.loads(p.read_text())
    base = ROOT.parent / 'colour' / 'scratch' / (r.key + '.fits') if field else None
    if (base is not None and not base.exists()) or (base is None and not file_for(r).exists()):
        return None
    xy, kernel, d, noise, jac, shifts = stamp(r,star,base)
    weight = common.response(xy,np.zeros(2),kernel).sum()
    accepted = bool(len(d) >= 23 and weight >= .90)
    out = dict(id=r.id,key=r.key,accepted=accepted,n_good=len(d),retained=weight)
    if accepted:
        f, e, s = fixed(xy,kernel,d,noise,np.zeros(2))
        out.update(flux=f,err_mJy=e,scatter=s,mJy=f*10**(.4*(star.Ksmag-8.176)))
        if not field and r.a_accepted:
            offset = np.array([r.a_dx,r.a_dy])
            out['aligned'] = fixed(xy,kernel,d,noise,offset)[0]
    p.write_text(json.dumps(out,default=lambda o:o.item()))
    return out


def extract(frame, field):
    catalog = pd.read_csv(ROOT.parent/'colour'/'targets.csv', dtype={'id':str}).set_index('id')
    results = []
    for r in frame.itertuples():
        if field and r.id == control.ID:
            continue
        star = catalog.loc[r.id] if field else target()
        item = fit_one(r,star,field)
        if item is None:
            raise RuntimeError(f'Missing image for {r.key}')
        results.append(item)
    keys = ['key','release','det','wave','mjd','accepted','flux']
    raw = frame[keys].rename(columns={'accepted':'free_ok','flux':'free_flux'})
    ans = pd.DataFrame(results).merge(raw,on='key',validate='one_to_one')
    assert (ans.key.str.startswith('cal') == field).all()
    return ans


def signed_spectrum(v,det):
    # Keep even zero or negative fluxes in the robust smoother. The control
    # routine works in log(mJy * micron^2). Transform to asinh in the same
    # units, fit with that routine, then invert at the requested wavelength.
    # At ordinary control fluxes the approximation to a log is very close.
    t = v.copy()
    t['mJy'] = np.exp(np.arcsinh(v.mJy*v.wave**2))/v.wave**2
    fitted = control.spectrum(t,det)
    def predict(wavelength):
        x = np.asarray(wavelength,float)
        return np.sinh(np.log(fitted(x)*x*x))/(x*x)
    return predict


def score(table):
    tests, loo, forecasts, samples = [], [], [], []
    for det in [5,6]:
        for version in ['primary','uncorrected','with_jk','with_apparent_K','blue10','no_bright_neighbour','aligned']:
            v = stars(table,det,version)
            predict = signed_spectrum(v,det)
            if version=='primary':
                for name, g in v.groupby('id'):
                    pred = signed_spectrum(v[v.id!=name],det)
                    y = control.within(g,det)
                    wave = y.wave.to_numpy()
                    base = pred(wave)
                    row = dict(id=name,det=det,n=len(y),ratio=np.median(y.mJy/base))
                    for temp in GRID:
                        added = model(temp,wave,y.mJy.to_numpy())
                        row['injected_'+str(temp)] = np.median(added/base)
                    loo.append(row)
            for release in ['dr1','qr3']:
                t = control.within(table[(table.id==ID)&table.accepted&(table.release==release)],det).copy()
                if version=='aligned':
                    if 'aligned' not in t:
                        continue
                    t = t[t.aligned.notna()].copy()
                    t['flux'] = t.aligned
                q = dict(version=version,det=det,release=release,n=len(t),controls=v.id.nunique())
                tests.append(q)
                if len(t) < control.MINIMUM:
                    continue
                wave = t.wave.to_numpy()
                base = predict(wave)
                flux = t.flux.to_numpy()
                ratio = np.median(flux/base)
                q.update(ratio=ratio, scatter=scatter(flux/base), difference_mJy=np.median(flux-base),
                         observed_mJy=np.median(flux),photosphere_mJy=np.median(base))
                if version != 'primary':
                    continue
                for f, b, x, key in zip(flux, base, wave, t.key):
                    samples.append(dict(det=det,release=release,wave=x,key=key,measured=f,
                                        photosphere=b,ratio=f/b))
                c = pd.DataFrame([row for row in loo if row['det']==det])
                q.update(loo_scatter=scatter(c.ratio.to_numpy()),high_rank=1+int((c.ratio>=ratio).sum()),
                         loo_min=c.ratio.min(),loo_max=c.ratio.max())
                for temp in GRID:
                    f = model(temp,wave,base)
                    forecasts.append(dict(det=det,release=release,temp=temp,observed_ratio=ratio,
                           ratio=np.median(f/base),n_ctrl=len(c),adjusted_mJy=np.median(f-base),
                           controls_at_or_below=int((c['injected_'+str(temp)]<=ratio).sum())))
    for name, d in [('forced_summary',tests),('forced_loo',loo),('forced_tested',forecasts),
                    ('forced_spectra',samples)]:
        pd.DataFrame(d).to_csv(ROOT / (name+'.csv'),index=False,float_format='%.9g')
    print(pd.DataFrame(tests).round(4).to_string(index=False))


def run():
    if '--warm' in sys.argv:
        cat = pd.read_csv(ROOT.parent/'colour'/'targets.csv',dtype={'id':str}).set_index('id')
        plan = pd.read_csv(ROOT.parent/'colour'/'selection.csv',dtype={'id':str})
        for r in plan.itertuples():
            fit_one(r,cat.loc[r.id],True)
        print('Cached',len(list(CACHE.glob('cal*.json'))),'controls')
        return
    path = ROOT / 'forced.csv'
    if '--score' not in sys.argv:
        measurements = pd.read_csv(ROOT/'photometry.csv',dtype={'id':str})
        rows = [extract(measurements,False),extract(control.data(),True)]
        pd.concat(rows,ignore_index=True).to_csv(path,index=False,float_format='%.11g')
    score(pd.read_csv(path,dtype={'id':str}))


if __name__ == '__main__':
    run()
