"""Translate two complex intensity spectra without losing the common frequency origin."""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.fft import rfft

ROOT=Path(__file__).resolve().parent
SCR=ROOT/'scratch'
SCR.mkdir(exist_ok=True)
C=299792.458
M=2**20
CENTER=520000
FREQ=np.arange(440000,601001,dtype=float)
REL=FREQ-CENTER
BANDS=[(5000.,5750.),(6000.,6800.)]
Q=np.arange(int(np.ceil(.005*M)),int(np.floor(.0625*M))+1)
DELAY=1000.*Q/M
LO=int(Q[0]-128)
HI=int(Q[-1]+129)
WIDTH=1024
PHASE=2.*np.pi/M

def air(freq):
    vacuum=2997924580./freq
    z=(1.e4/vacuum)**2
    return vacuum/(1+5.792105e-2/(238.0185-z)+1.67917e-3/(57.362-z))

WAVE=air(FREQ)
assert WAVE[0]>6800 and WAVE[-1]<5000 and np.all(np.diff(WAVE)<0)
GROUP=[np.flatnonzero((WAVE>=lo)&(WAVE<=hi)) for lo,hi in BANDS]

def grid(wave,signal):
    assert np.all(np.diff(wave)>0)
    v=np.interp(WAVE,wave,signal,left=np.nan,right=np.nan)
    for indices in GROUP:
        a=v[indices]
        ok=np.isfinite(a)
        assert ok.sum()>.3*len(indices)
        # Keep zeros at all missing bins after removing the small in-band mean.
        yield np.where(ok,a-np.mean(a[ok]),0.)

def transforms(wave,signal):
    x=np.zeros(M,dtype='f4')
    for indices,a in zip(GROUP,grid(wave,signal)):
        x.fill(0.)
        x[REL[indices].astype(int)]=a
        yield rfft(x,overwrite_x=True,workers=1)[LO:HI].copy()

def direct(indices,a,q,v):
    # Positive velocity indicates recession. Undo that redshift before evaluating the phase.
    x=FREQ[indices]*np.exp(v/C)-CENTER
    return np.sum(a*np.exp(-1j*PHASE*q*x))

def shift(spec,v,q):
    # spec has a final axis in delay bins. The preceding axes, if any, index exposures.
    # A scalar q and an array v give all velocity assignments for that clock.
    factor=np.expm1(np.asarray(v)/C)
    delta=q*factor
    u=q+delta-LO
    idx=np.floor(u).astype('i4')
    d=u-idx
    assert np.min(idx)>=2 and np.max(idx)+3<spec.shape[-1]
    result=np.zeros((*spec.shape[:-1],*np.shape(u)),dtype='c16')
    # Six-point Lagrange interpolation near the central pair.
    for j in range(-2,4):
        weight=1.
        for k in range(-2,4):
            if k!=j:weight=weight*((d-k)/(j-k))
        result+=spec[...,idx+j]*weight
    return result*np.exp((-1j*PHASE*CENTER)*delta)

def standard(x):
    # Adjacent blocks cover about 0.977 ps each. Merge a small final block.
    n=len(x)
    scale=np.empty(n)
    for ix in np.array_split(np.arange(n),max(1,round(n/WIDTH))):
        scale[ix]=np.median(abs(x[ix]))/np.sqrt(2*np.log(2.))
    assert np.isfinite(scale).all() and (scale>0.).all()
    return x/scale,scale

def stacked(terms):
    total=np.zeros((2,len(Q)),dtype='c16')
    for i,(pair,vel) in enumerate(terms):
        for b in range(2):total[b]+=shift(pair[b],vel,Q)
    result=[standard(x/np.sqrt(i+1)) for x in total]
    return np.stack([r[0] for r in result]),np.stack([r[1] for r in result])

def project(z,phase):
    return np.real(z*np.exp(-1j*phase))

def peaks(z,n=3):
    phases=np.angle(z.sum(axis=0))
    score=project(z,phases).min(axis=0)
    selected=[]
    for _ in range(n):
        k=score.argmax()
        assert np.isfinite(score[k])
        selected.append(k)
        score[abs(DELAY-DELAY[k])<.1]=-np.inf
    return np.array(selected),phases
