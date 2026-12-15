"""Post-integration, idealized sinusoidal power perturbations on real spectral backgrounds."""
import numpy as np
from archive import FILES,write,locked
from receiver import Window,metrics

DELAY=80.35
RATE=13.25
PHASE=.7
DEPTH=(.02,.10,.30,.60)


def signal(w,depth,bits,kind):
    turn=DELAY*w.x[None,:]+RATE*w.y[:,None]
    avg=w.raw.mean(axis=1,keepdims=True)
    if kind=="static":
        # A fixed ripple under a broadband gain change. Both enter before normalization.
        return (w.raw+depth*avg*np.cos(2*np.pi*DELAY*w.x[None,:]+PHASE))*(1+.4*np.sin(2*np.pi*RATE*w.y[:,None]))
    s=np.repeat(bits,w.step)[:w.n]
    return w.raw+depth*avg*s[:,None]*np.cos(2*np.pi*turn+PHASE)


def planted(w,depth,kind,rng):
    count=(w.n+w.step-1)//w.step
    bits=np.ones(count,dtype=int)
    if w.key!="A" and kind=="switch":
        n=w.n//w.step
        bits[:n//2]=-1
        rng.shuffle(bits[:n])
    return Window(w.r,w.key,signal(w,depth,bits,kind)),bits[:w.n//w.step]


def run():
    output=[]
    for r in FILES:
        windows=[Window(r,k) for k in "ABC"]
        for kind in ("switch","steady","static"):
            for depth in DEPTH:
                rng=np.random.default_rng(8306)
                a,_=planted(windows[0],depth,kind,rng)
                f,=a.discover((1,))
                d,freq=f["delay_bin"],f["rate_bin"]
                matched=int(abs(d-DELAY)<.5 and abs(freq-RATE)<.5)
                for w in windows[1:]:
                    b,bits=planted(w,depth,kind,rng)
                    z=b.project(f)
                    summary=metrics(z)
                    decoded=np.where(z[3].real>=0,1,-1)
                    output.append(dict(pulsar=r["pulsar"],kind=kind,contrast=depth,window=w.key,
                                       delay_bin=d,rate_bin=freq,acquired=matched,
                                       errors=int(sum(decoded!=bits)) if kind=="switch" else "",
                                       symbols=len(bits),steady=summary["steady"],signed=summary["signed"],
                                       axis=summary["axis"],symbol_ratio=summary["symbol_ratio"]))
    return output


if __name__=="__main__":
    locked()
    write("injections.csv",run())
