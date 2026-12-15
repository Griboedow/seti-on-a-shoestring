"""Fit the shape of the conditional thermal component with a free stellar amplitude."""
import numpy as np
import pandas as pd
from spx_score import ROOT, stars, control, model, scatter, GRID, ID
from spx_forced import signed_spectrum


def project(x,y,det,err):
    # Each detector has equal total weight. An unconstrained intercept absorbs
    # a shared error in the normalization of the stellar spectrum.
    weight = np.array([1./np.sum(det==v) for v in det])
    dx = x-np.average(x,weights=weight)
    coeff = weight*dx/np.sum(weight*dx*dx)
    linear = coeff@y
    intercept = np.average(y-x*linear,weights=weight)
    delta = np.sqrt(np.sum((coeff*err)**2))
    # Pseudo-Huber weights with a fixed 3% scale in normalized flux.
    a,b = intercept,linear
    design = np.column_stack([np.ones(len(dx)),x])
    for _ in range(50):
        scale = np.sqrt(weight/np.hypot(1.,(y-a-b*x)/.03))
        p,q = np.linalg.lstsq(scale[:,None]*design,scale*y,rcond=None)[0]
        if np.max(abs(a+b*x-p-q*x))<1.e-10:
            a,b = p,q
            break
        a,b = p,q
    return dict(amplitude=b,scale=a,linear=linear,naive_se=delta)


def scores(points,method,name,rel):
    rows = []
    for mode,c in [('both',points),('D6',points[points.det==6])]:
        if c.det.nunique()!=(2 if mode=='both' else 1) or c.groupby('det').size().min()<7:
            continue
        w,p = c.wave.to_numpy(),c.photosphere.to_numpy()
        y,e = c.measured.to_numpy()/p,c.err_mJy.to_numpy()/p
        for temp in GRID:
            x = model(temp,w,p)/p-1.
            r = project(x,y,c.det.to_numpy(),e)
            rows.append(dict(method=method,id=name,release=rel,scope=mode,temp=temp,
                             n=len(c),span=x.max()-x.min(),**r))
    return rows


def run():
    rows = []
    for method,prefix,predict in [('free','',control.spectrum),('forced','forced_',signed_spectrum)]:
        if method=='free':
            lib = control.data()
            measured = pd.read_csv(ROOT/'photometry.csv',dtype={'id':str})
        else:
            lib = pd.read_csv(ROOT/'forced.csv',dtype={'id':str})
            measured = lib[lib.id==ID]
        points = pd.read_csv(ROOT/(prefix+'spectra.csv')).merge(measured[['key','err_mJy']],
                                                                 on='key',validate='one_to_one')
        for rel,t in points.groupby('release'):
            rows.extend(scores(t,method,ID,rel))
        library = []
        for det in [5,6]:
            v = stars(lib,det,'primary')
            for name,g in v.groupby('id'):
                other = predict(v[v.id!=name],det)
                t = control.within(g,det).copy()
                t['photosphere'] = other(t.wave)
                t['measured'] = t.mJy
                t['err_mJy'] = t.mJy/t.snr if method=='free' else t.err_mJy*t.mJy/t.flux
                library.append(t[['id','det','wave','photosphere','measured','err_mJy']])
        for name,g in pd.concat(library,ignore_index=True).groupby('id'):
            rows.extend(scores(g,method,name,'dr1'))
    table = pd.DataFrame(rows)
    table.to_csv(ROOT/'tilt_controls.csv',index=False,float_format='%.10g')
    records = []
    for name,r in table[table.id==ID].iterrows():
        t = table[(table.id!=ID)&(table.method==r.method)&(table.scope==r.scope)&(table.temp==r.temp)]
        v = t.amplitude.to_numpy()
        row = r.drop('id').to_dict()
        row.update(controls=len(t),higher=int((v>=r.amplitude).sum()),median=np.median(v),scatter=scatter(v),
                   full_le=int(((v+1.)<=r.amplitude).sum()),p05=np.quantile(v,.05),p95=np.quantile(v,.95))
        records.append(row)
    ans = pd.DataFrame(records)
    ans.to_csv(ROOT/'tilt_summary.csv',index=False,float_format='%.9g')
    print(ans[ans.temp.isin([600,1000])].round(4).to_string(index=False))


if __name__ == '__main__':
    run()
