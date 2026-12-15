"""Conditional sensitivity once a line centre has been acquired."""
from concurrent.futures import ProcessPoolExecutor
import numpy as np
from bands import build
from rules import average, settings, best
from voltage import LINES, BLOCKS, BASE, N, write, read
from search import locked

CASES = [("binary",g,a) for g in (-2,2) for a in (1,2,4)]
CASES += [(s,-2,4) for s in ("changed","iid","carrier","autonomous")]
REPS = 8
STEP = 4


def waveform(line,rep,stage,law,g):
    rng = np.random.default_rng([91325,int(line),rep,int(stage=="B"),int(g>0)])
    shape = (len(BLOCKS),N//BASE//STEP)
    radians = 2*np.pi
    phi0 = rng.uniform(-np.pi,np.pi,(len(BLOCKS),1))
    if law == "iid":
        return np.exp(1j*rng.uniform(-np.pi,np.pi,shape))
    if law == "carrier":
        return np.exp(1j*(phi0+.15*np.arange(shape[1])))
    theta = .71+np.pi*(law=="changed" and stage=="B")
    innovation = (rng.normal(0,.01,shape) if law=="autonomous"
                  else rng.choice([-.25,.25],size=shape)*np.pi)
    d = np.empty(shape)
    d[:,0] = rng.uniform(0,radians,size=shape[0])
    for j in range(1,shape[1]):
        d[:,j] = (g*d[:,j-1]+theta+innovation[:,j]) % radians
    return np.exp(1j*(phi0+d.cumsum(axis=-1)))


def plant(z,line,rep,stage,law,g,amp):
    rms = np.sqrt(np.mean(abs(average(z[0,0],STEP))**2))
    y = z.copy()
    y[0,0] += amp*rms*np.repeat(waveform(line,rep,stage,law,g),STEP,axis=-1)
    return y


def one(args):
    line,a,b = args
    trials = []
    for rep in range(REPS):
        for law,g,amp in CASES:
            fit = best(settings(plant(a,line,rep,"A",law,g,amp)))
            out, = settings(plant(b,line,rep,"B",law,g,amp),fit)
            gate = min(fit["margin"],out["margin"]) >= 0
            same = fit["width"] == STEP and fit["pol"] == 0 and fit["g"] == g
            trials.append(dict(line=line,rep=rep,law=law,g=g,amplitude=amp,pol=fit["pol"],
                               width=fit["width"],selected_g=fit["g"],theta=fit["theta"],
                               margin_a=fit["margin"],margin_b=out["margin"],gate=int(gate),
                               recovered=int(gate and same and law=="binary")))
    return trials


def totals(rows):
    for law,g,amp in CASES:
        group = [r for r in rows if r["law"] == law and int(r["g"]) == g and int(r["amplitude"]) == amp]
        yield dict(law=law,g=g,amplitude=amp,n=len(group),gate=sum(int(r["gate"]) for r in group),
                   recovered=sum(int(r["recovered"]) for r in group))


if __name__ == "__main__":
    bank = locked()
    a = build("A")[1]
    b = build("B",bank)[1]
    with ProcessPoolExecutor(4) as pool:
        trials = [r for group in pool.map(one,[(l,a[l],b[l]) for l in LINES]) for r in group]
    write("injections.csv",trials)
    write("sensitivity.csv",list(totals(trials)))
    for r in totals(trials):
        print(r)
