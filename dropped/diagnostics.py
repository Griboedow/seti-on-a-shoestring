"""Follow up selected images in raw counts, extra pixels and at common times."""
import sys
import warnings

import numpy as np
import pandas as pd
from astropy.io import fits

from acquire import path, ROOT
from pixels import measure, read


def scale(v):
    return 1.4826 * np.nanmedian(abs(v - np.nanmedian(v, axis=0)), axis=0)


def ratio(num, den):
    return num/den if np.isfinite(den) and den > 0 else np.nan


def subtract(data, ids, sides):
    return data[ids] - sum(np.nanmedian(data[s], axis=1) for s in sides)/2


def raw_checks(host, info, event):
    """Fixed offsets cancel in differences on one stamp, using the same readout mode."""
    _, p = read(host, info)
    with fits.open(path(info.kepid, info.quarter)) as h:
        mask = h[2].data
        y, x = np.where(mask > 0)
        ap = (mask[y,x] & 2) != 0
        data = h[1].data
        raw, flux, cr = [data[k][:,y,x].astype(float) for k in ('RAW_CNTS','FLUX','COSMIC_RAYS')]
    cr = np.nan_to_num(cr)
    raw[raw == -1] = np.nan
    c = p['cadence']
    i, = np.flatnonzero(c == event.cadence)
    phase = abs((p['t'] - p['epoch'] + p['period']/2) % p['period'] - p['period']/2)
    valid = (p['quality'] & ~(16 | 128 | 2048)) == 0
    valid &= np.isfinite(p['t']) & np.all(np.isfinite(flux[:,ap]), axis=1)
    # Compare with nearby out-of-transit images. Reconstruct the same baseline windows.
    pool = p['outside']
    use = pool[(abs(c[pool]-event.cadence) <= 100) & (pool != i)]
    ids = np.r_[i, use]
    sides = []
    for sign in (-1,1):
        wanted = c[ids,None] + sign*np.arange(1,5)
        js = np.searchsorted(c, wanted).clip(max=len(c)-1)
        good = valid[js] & (c[js] == wanted) & (phase[js] > .7*p['duration'])
        if event.test == 'center':
            sel = (p['orbit']==event.orbit) & valid
            offset = sign * (p['t'] - p['epoch'] - event.orbit*p['period']) / p['duration']
            center = np.flatnonzero(sel & (offset >= .8) & (offset <= 1.6))
            width = max(len(center), 4)
            js = np.pad(js, ((0,0),(0,width-4)))
            good = np.pad(good, ((0,0),(0,width-4)))
            good[0] = False
            good[0,:len(center)] = True
            js[0,:len(center)] = center
        sides.append(np.where(good,js,len(c)))
    def contrasts(a):
        return subtract(np.r_[a,np.full((1,len(ap)),np.nan)],ids,sides)
    with warnings.catch_warnings():
        warnings.filterwarnings('ignore', 'All-NaN slice encountered')
        r, f = contrasts(raw), contrasts(flux)
        expected = np.nanmedian(flux[pool],axis=0).clip(min=0)
        expected[ap] = p['source']
    temp = p['templates'][1-p['orbit'][i] % 2]
    clean = f[0,ap].copy()
    if event.test == 'center':
        clean += temp
    def score(keep):
        return measure(clean[None,keep], cr[i,ap][None,keep], temp[None,keep],p['noise'][keep])
    m = score(np.ones(ap.sum(),bool))
    np.testing.assert_allclose(m['score'][0],event.score,rtol=1e-8)
    f += cr[ids]
    others = (~ap) & (np.mean(np.isfinite(flux),axis=0) >= .9) & np.isfinite(f[0])
    ext = others.copy()
    for side in sides:
        jj = side[0][side[0] < len(c)]
        ext &= (np.isfinite(flux[jj]).sum(axis=0) >= 2) & (cr[jj] == 0).all(axis=0)
    sky = others & (expected <= np.nanmedian(expected[others]) if others.any() else False)
    offset = np.nanmedian(r[:,sky],axis=1) if sky.any() else np.full(len(ids),np.nan)
    raw_net = r[:,ap].sum(axis=1)-offset*ap.sum()
    frac = event.amplitude*temp.sum()/p['source'].sum()
    if event.test == 'center':
        # Raw images at transit contain the deficit too. Report their net excess as observed.
        frac = (event.amplitude-1)*temp.sum()/p['source'].sum()
    prediction = expected*frac
    sig = scale(f[1:])
    ext &= np.isfinite(sig) & (sig > 0) & (expected > 0)
    w = expected[ext]/sig[ext]**2
    proj = f[:,ext] @ w
    pred = prediction[ext] @ w
    noise = scale(proj[1:])
    raw_noise = scale(raw_net[1:])
    label = dict(kepid=info.kepid,quarter=info.quarter,cadence=event.cadence,test=event.test)
    summary = dict(**label,quality=p['quality'][i],pixels=ap.sum(),corrected=(cr[i,ap]>0).sum(),
                   other_corrected=(cr[i,~ap]>0).sum(),n_ref=len(use),n_sky=sky.sum(),
                   raw_counts=raw_net[0],raw_scale=raw_noise,raw_score=ratio(raw_net[0],raw_noise),
                   n_extra=ext.sum(),extra_pred=ratio(pred,noise),extra_obs=ratio(proj[0],noise),
                   extra_discrepancy=ratio(proj[0]-pred,noise),
                   peak_extra=abs(f[0,ext]/sig[ext]).max(initial=0),fraction=frac)
    details = []
    for j in range(len(x)):
        row = dict(**label,x=x[j],y=y[j],optimal=int(ap[j]),sky=int(sky[j]),extra=int(ext[j]),
                   usual=expected[j],raw=r[0,j]-offset[0],observed=f[0,j],removed=cr[i,j],
                   scatter=sig[j],expected=prediction[j])
        if ap[j]:
            k = ap[:j].sum()
            row['expected'] = temp[k]*(event.amplitude-(event.test=='center'))
            without = score(np.arange(ap.sum()) != k)
            row.update(without_score=without['score'][0],without_cos=without['cosine'][0],
                       without_good=int(without['good'][0]))
        details.append(row)
    summary.update(min_score=np.nanmin([d.get('without_score',np.nan) for d in details]),
                   min_cos=np.nanmin([d.get('without_cos',np.nan) for d in details]),
                   without_good=sum(d.get('without_good',0) for d in details))
    return summary, details


def common(files, event):
    """Count same-cadence flags for comparison stars and the same output separately."""
    rows = []
    for r in files[(files.status=='ok') & (files.quarter==event.quarter)
                   & (files.kepid!=event.kepid)].itertuples():
        with fits.open(path(r.kepid,r.quarter)) as h:
            a = h[1].data
            ix = np.flatnonzero(a['CADENCENO']==event.cadence)
            if len(ix):
                qual = a['QUALITY'][ix[0]]
                rows.append(dict(channel=r.channel,flag=int(bool(qual & 128)),
                                 usable=int((qual & ~(16|128|2048))==0)))
    q = pd.DataFrame(rows,columns=['channel','flag','usable'])
    q = q[q.usable == 1]
    near = q[q.channel==event.channel]
    return dict(other_stars=len(q),other_flags=q.flag.sum(),same_channel=len(near),
                same_flags=near.flag.sum())


def run(stage, folder=ROOT):
    prefix = folder/stage
    events = pd.read_csv(str(prefix)+'_events.csv')
    files = pd.read_csv(str(prefix)+'_files.csv')
    hosts = pd.read_csv(ROOT/'hosts.csv').set_index('kepid',drop=False)
    rows, pixels = [], []
    for e in events[events.match==1].itertuples():
        info = files[(files.kepid==e.kepid) & (files.quarter==e.quarter)].iloc[0]
        r, d = raw_checks(hosts.loc[e.kepid],info,e)
        r.update(common(files,e))
        rows.append(r)
        pixels.extend(d)
    if rows:
        print(pd.DataFrame(rows).round(3).to_string(index=False))
        for name,table in [('checks',rows),('pixels',pixels)]:
            pd.DataFrame(table).to_csv(str(prefix)+'_'+name+'.csv',index=False,float_format='%.10g')


if __name__ == '__main__':
    run('late' if '--late' in sys.argv else 'early')
