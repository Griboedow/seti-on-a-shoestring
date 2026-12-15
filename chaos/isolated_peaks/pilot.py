"""Intensity and centering diagnostics of the fixed four-channel Vela pilot."""
import sys
import numpy as np
from scipy.ndimage import uniform_filter1d
from ranges import HERE, manifest, get
from scout import delay, P0

SPINS = (4,12,24,40,56,72,88,104,120,136,152)
HALF = 3072
PHASE = 35216
PILOT = [(0,int(PHASE+n*P0-HALF),2*HALF+1120) for n in SPINS]
CHAN = slice(214,218)


def cut(spec):
    arrays,quality = [],[]
    for raw,f,o,s,good in get(*spec,CHAN):
        assert np.all(good)
        scaled = (raw.astype(float)-127.5)*s+o
        # Uncalibrated instrumental products. Only I enters the timing pilot.
        arrays.append(scaled)
        quality.append((raw==0)|(raw==255))
    raw = np.concatenate(arrays,axis=0)
    sat = np.concatenate(quality,axis=0)
    idx = np.arange(spec[2]-1120)[:,None]+np.rint(delay(f)).astype(int)
    return raw[idx,:,np.arange(4)].transpose(0,2,1),sat[idx,:,np.arange(4)].transpose(0,2,1)


def profile(spec):
    x,sat = cut(spec)
    u = x[:,:2].sum(axis=1)
    baseline = u[np.r_[:512,len(u)-512:len(u)]]
    centered = (u-baseline.mean(axis=0))/baseline.std(axis=0)
    v = centered.sum(axis=1)*.5
    return v,sat[:,:2].mean(axis=(1,2))


def replay():
    manifest("centering",PILOT,True)
    y,q = zip(*(profile(t) for t in PILOT))
    return dict(y=np.stack(y),q=np.stack(q))


def describe(s):
    y,q = s["y"],s["q"]
    sm = uniform_filter1d(y,96,axis=1)
    loc = np.argmax(sm,axis=1)-HALF
    edges = np.r_[:512,len(y[0])-512:len(y[0])]
    import pandas as pd
    return pd.DataFrame(dict(spin=SPINS,delta=loc,max96=sm.max(axis=1),clip=q.mean(axis=1),
                             guard=y[:,edges].std(axis=1),edge=np.max(sm[:,edges],axis=1)))


if __name__=="__main__":
    if "--fetch" in sys.argv:
        manifest("centering",PILOT)
    f = HERE/"centering.npz"
    if not f.exists():
        np.savez_compressed(f,**replay())
    with np.load(f) as s:
        print(describe(s).round(5).to_string(index=False))
