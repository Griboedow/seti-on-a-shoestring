"""Shared photons for a smooth envelope and fixed-fluence unresolved flashes."""
import sys
from pathlib import Path
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT.parent/'shutterloss'))
from response import SKY, distribution,coadd

SHAPE = distribution(np.array(0.),np.array(0.),(.12,-.08))
COUNT = 2048
CASES = [(0.,1),(.15,1),(.30,1),(.50,1),(.30,2)]


def envelope(samples,portion,width):
    # The central pair of reads shares the peak in the two-read control.
    slope = np.gradient(samples)
    excess = samples[:,None]+slope[:,None]*((np.arange(10)+.5)/10-.5)
    excess *= 1-portion
    peak = samples.argmax()
    excess[peak,4:4+width] += 10*samples.sum()*portion/width
    assert np.all(1+excess>0.)
    assert np.isclose(excess.sum(),10*samples.sum())
    return excess


def observe(rng,rate,excess):
    means = 2*(SKY+rate*(1+excess[...,None])*SHAPE)
    raw = rng.poisson(means,size=(COUNT,6,10,9))
    charge = raw+rng.normal(0.,9.,raw.shape)
    products = coadd(charge,rate)
    return -products[...,1].mean(axis=1)


def run():
    df = pd.read_csv(ROOT/'peaks.csv')
    rows = []
    for i,r in enumerate(df.itertuples()):
        samples = np.array([getattr(r,f'sample{k}') for k in range(6)])
        assert np.isclose(samples.mean(),r.amplitude)
        rng = np.random.default_rng([r.tic,r.sector,r.cadence,9120])
        null = observe(rng,r.base,np.zeros((6,10)))
        baseline = np.median(null)
        scale = np.median(abs(null-baseline))*1.4826
        for portion,width in CASES:
            value = observe(rng,r.base,envelope(samples,portion,width))-baseline
            cut = max(.15*r.amplitude,5*r.noise)
            model_cut = max(.15*r.amplitude,5*scale)
            rows.append(dict(tic=r.tic,sector=r.sector,cadence=r.cadence,portion=portion,width=width,
                             trials=COUNT,empirical=(value>=cut).sum(),modeled=(value>=model_cut).sum(),
                             negative=(-value>=cut).sum(),model_scale=scale,sector_scale=r.noise,
                             median=np.median(value)/r.amplitude))
        if i%20==0:
            print(i+1,len(df),flush=True)
    table = pd.DataFrame(rows)
    table.to_csv(ROOT/'trials.csv.gz',index=False,float_format='%.11g',
                 compression={'method':'gzip','mtime':0})
    totals = table.groupby(['portion','width'])[['trials','empirical','modeled','negative']].sum()
    print(totals)
    totals.to_csv(ROOT/'recovery.csv')


if __name__=='__main__':
    run()
