"""Passband approximations and the exact SPHEREx target statistics."""
from pathlib import Path
import sys
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent
SCR = ROOT/'scratch'
COLOUR = ROOT.parent/'colour'
sys.path.insert(0,str(COLOUR))
import spectrum as control

ID = control.ID
RELEASES = ['dr1','qr3']
FAMILIES = ['ACES','BT']
BLUE = (2.18,2.26)
RED = (2.31,2.405)


def models():
    return pd.read_csv(ROOT/'models.csv')


def raw(name):
    with np.load(SCR/(name+'.npz')) as f:
        return {key:f[key] for key in f.files}


def fid(family,temperature=3200,metal=0.,gravity=5.):
    return f'{family.lower()}{temperature}_{gravity:.1f}_{metal:+.1f}'


def d3_metadata():
    # Keep D3 flux information outside the model-prediction pipeline.
    q = pd.read_csv(ROOT.parent/'binary'/'fits.csv',usecols=['key','det','release','wave','width'])
    q = q[(q.det==3)&(q.wave.between(*BLUE)|q.wave.between(*RED))]
    return q.rename(columns={'width':'bandwidth'}).reset_index(drop=True)


def d6_data():
    data = control.data()
    stars = control.pool(data,6)
    target = data[(data.id==ID)&data.accepted]
    target = control.within(target,6).copy().reset_index(drop=True)
    target['reference'] = control.spectrum(stars,6)(target.wave)
    return target,stars


def convolve(model,points,kind='gaussian',velocity=0.,quality=4.):
    """Approximate photon-weighted Fnu as integral(Fnu T dλ/λ) / integral(T dλ/λ).

    Compute a conservative coverage fraction in library spectra. Never extend a
    valid spectral sample through a large gap in the telluric correction.
    """
    wave,flux = model['wave'],model['fnu']
    empirical = 'snr' in model
    if empirical:
        ok = model['snr']>quality
        wave,flux = wave[ok],flux[ok]
    left = np.r_[0.,np.diff(wave)]*.5
    right = np.r_[np.diff(wave),0.]*.5
    if empirical:
        for win in [(1.98,2.56),(3.68,4.35),(4.40,5.19)]:
            mask = (wave>=win[0])&(wave<=win[1])
            if mask.sum()>1:
                # Limit the support of each side of a bin to 0.62 native steps.
                cap = .62*np.median(np.diff(wave[mask]))
                left[mask] = np.minimum(left[mask],cap)
                right[mask] = np.minimum(right[mask],cap)
    dx = (left+right)/wave
    weights = {'gaussian':1.,'narrow':.8,'broad':1.2,'box':1.}
    out = []
    shift = 1.+np.broadcast_to(velocity,len(points))/299792.458
    for (x,w),dv in zip(points[['wave','bandwidth']].to_numpy(),shift):
        x,w = x/dv,w*weights[kind]/dv
        s = w/(2*np.sqrt(2*np.log(2.)))
        half = w*.5 if kind=='box' else 4.*s
        i,j = np.searchsorted(wave,[x-half,x+half])
        if j<=i:
            out.append((np.nan,0.))
            continue
        p = dx[i:j]
        area = w/x
        if kind!='box':
            p = p*np.exp(-.5*((wave[i:j]-x)/s)**2)
            area = np.sqrt(2.*np.pi)*s/x
        out.append((p@flux[i:j]/p.sum(),min(p.sum()/area,1.)))
    return np.array(out).T


def synthetic_reference(stars,model,points,kind='gaussian'):
    v = stars.copy()
    a,frac = convolve(model,v,kind)
    assert frac.min()>.995 and np.isfinite(a).all()
    v['mJy'] = a
    return control.spectrum(v,6)(points.wave)


def index(y,red,minimum=3):
    ok = np.isfinite(y)
    a = y[ok & ~red]
    b = y[ok & red]
    c = np.median(b)/np.median(a)-1. if min(len(a),len(b))>=minimum else np.nan
    return c,len(a),len(b)


def d3_ratio(q,f,release):
    sel = (q.release==release).to_numpy()
    red = q.wave.between(*RED).to_numpy()
    return index((f*q.wave.to_numpy()**2)[sel],red[sel],3 if release=='dr1' else 2)


def d6_ratio(q,f,release):
    sel = (q.release==release).to_numpy()
    return index(np.asarray(f)[sel],q.wave.to_numpy()[sel]>4.8)
