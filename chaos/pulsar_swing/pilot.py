"""Lock timing, check the switched reference and fold only the two science powers."""
import argparse
import numpy as np
from archive import HERE, Reader, PERIOD, SHIFT, pin, compare, record

PLAN = ["intake.md","archive.py","pilot.py"]
PILOT = ["intake.json","cal_ranges.json","timing_ranges.json","pilots.npz","pilot.json"]


def scale(x,axis=0):
    q = np.percentile(x,[16,84],axis=axis)
    return (q[1]-q[0])/2


def diode(x,end,valid):
    p = (np.arange(len(x))+.5)*64e-6*11.123
    i = x[:,:2,valid].sum(axis=(1,2))
    def score(a):
        high = (p-a)%1<.5
        return i[high].mean()-i[~high].mean()
    phase = max(np.arange(256)/256,key=score)
    f = (p-phase)%1
    high = (f>=.05)&(f<.45)
    low = (f>=.55)&(f<.95)
    def diff(keep):
        return x[high&keep].mean(axis=0)-x[low&keep].mean(axis=0)
    d = diff(True)
    se = np.sqrt(x[high].var(axis=0)/high.sum()+x[low].var(axis=0)/low.sum())
    r = d[2]+1j*d[3]
    ratio = abs(r)/np.sqrt(np.where(d[0]*d[1]>0,d[0]*d[1],1.))
    clip = end.mean(axis=(0,1))
    use = valid&(d[:2]>=5*se[:2]).all(axis=0)&(d[:2]>0).all(axis=0)&(ratio>=.2)&(clip<=.01)
    first = np.arange(len(x))<len(x)//2
    a,b = diff(first),diff(~first)
    err = np.rad2deg(np.angle((a[2]+1j*a[3])*(b[2]-1j*b[3])))
    masks = [use&(np.arange(64)%2==k) for k in (0,1)]
    rms = [float(np.sqrt(np.mean(err[m]**2))) if m.any() else 180. for m in masks]
    count = [int(m.sum()) for m in masks]
    info = dict(phase=float(phase),counts=count,half_phase_rms_deg=rms,
                qualified=min(count)>=24 and max(rms)<=10)
    return info,dict(diff=d,se=se,clip=clip,angle_delta=err,channels=use)


def timing(x,ok):
    i = x.sum(axis=1)
    sd = scale(i)
    ok = ok&(sd>0)
    y = np.clip((i[:,ok]-np.median(i[:,ok],axis=0))/sd[ok],-30,30)
    idx = np.arange(5588)[:,None]+128+np.rint(np.arange(3)*PERIOD).astype(int)
    folds = []
    for sign in (1,0,-1):
        times = idx[...,None]+sign*SHIFT[ok]
        z = y[times,np.arange(ok.sum())].mean(axis=(1,2))
        folds.append(np.mean([np.roll(z,j) for j in range(-7,9)],axis=0))
    folds = np.array(folds)
    k = int(folds[0].argmax())
    level = (folds[0,k]-np.median(folds[0]))/scale(folds[0])
    result = dict(phase=k+128,peaks=folds.max(axis=1).tolist(),robust_snr=float(level),
                  qualified=bool(level>10 and folds[0,k]>folds[1:].max()))
    return result,dict(folds=folds,clock_channels=ok)


def run(online=False):
    pin("intake.json",PLAN,online)
    cal = Reader("cal",online)
    ci,cd = diode(*cal.read(0,8192))
    cal.close("cal")
    print("Diode",ci,flush=True)
    sci = Reader("obs",online)
    samples,_,ok = sci.read(0,18000,products=2)
    ti,td = timing(samples,ok)
    sci.close("timing")
    print("Timing",ti,flush=True)
    compare("pilots.npz",dict(**cd,**td),online)
    record("pilot.json",dict(diode=ci,timing=ti),online)
    pin("pilot_lock.json",PILOT,online)


if __name__=="__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--fetch",action="store_true")
    run(cli.parse_args().fetch)
