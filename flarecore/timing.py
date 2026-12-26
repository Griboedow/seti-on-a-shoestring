"""Inject pulses at random read phases, with two distinct noise models."""
import numpy as np
import pandas as pd

from excess import ROOT,targets,paired
from simulate import SHAPE,COUNT,SKY,coadd,envelope

WIDTHS = [.1,.5,1.,2.,3.,4.]


def timed(y,part,width,phase):
    k = y.argmax()
    lo = max(k*20.,width/2.)
    hi = min((k+1)*20.,120.-width/2.)
    start = lo+(hi-lo)*phase-width/2.
    left = np.arange(60)*2.
    pulse = np.clip(np.minimum(left+2.,start[:,None]+width)-np.maximum(left,start[:,None]),0.,2.)
    assert np.allclose(pulse.sum(1),width)
    add = pulse.reshape(-1,6,10)*(part*10*y.sum()/width)
    values = (1-part)*envelope(y,0.,1)+add
    assert np.allclose(values.sum(axis=(1,2)),10*y.sum())
    crossed = (pulse>0.).sum(axis=1)>1
    boundary = ((add>0.).any(axis=2)).sum(axis=1)>1
    return values, crossed, boundary


def difference(rng,rate,samples):
    means = 2*(SKY+rate*(1+samples[...,None])*SHAPE)
    raw = rng.poisson(means)+rng.normal(0.,9.,means.shape)
    residual = -coadd(raw,rate)[:,:,1].mean(axis=1)
    # Noiseless coadd of a fixed profile has the same most and least
    # illuminated reads in every pixel.
    kept = samples.sum(2)-samples.min(2)-samples.max(2)
    ideal = (samples.mean(2)-kept/8).mean(1)
    return residual,ideal


def run():
    data = pd.read_csv(ROOT/'peaks.csv')
    rows = []
    for _,a,b in targets():
        events = data[(data.tic==a.archive_tic)&(data.sector==a.sector)]
        if not len(events):
            continue
        f,s,idx,use,avg,gain,R,noise = paired(a,b)
        quiet = use&(s.q==0)&(f.q[idx]==0).all(axis=1)
        for e in events.itertuples():
            y = np.array([getattr(e,f'sample{i}') for i in range(6)])
            rng = np.random.default_rng([e.tic,e.sector,e.cadence,25106])
            pool = quiet&(abs(s.cad-e.cadence)>=30)
            residual = (R[pool]-np.median(R[pool]))/e.base
            assert np.isclose(e.noise,noise/e.base)
            limit = max(.15*e.amplitude,5*e.noise)
            base,_ = difference(rng,e.base,np.zeros((COUNT,6,10)))
            for part in [.3,.5]:
                phase = rng.random(COUNT)
                background = rng.choice(residual,size=COUNT)
                for width in WIDTHS:
                    excess,cross,boundary = timed(y,part,width,phase)
                    obs,ideal = difference(rng,e.base,excess)
                    passed = obs-np.median(base)>=limit
                    check = ideal+background>=limit
                    rows.append(dict(tic=e.tic,sector=e.sector,cadence=e.cadence,
                        part=part,width=width,trials=COUNT,passed=passed.sum(),measured=check.sum(),
                        one=(~cross).sum(),one_pass=(~cross&passed).sum(),
                        split=(cross&~boundary).sum(),split_pass=(cross&~boundary&passed).sum(),
                        boundary=boundary.sum(),boundary_pass=(boundary&passed).sum()))
        print(a.archive_tic,a.sector,len(rows),flush=True)
    records = pd.DataFrame(rows)
    records.to_csv(ROOT/'timing_trials.csv.gz',index=False,compression={'method':'gzip','mtime':0})
    totals = records.groupby(['part','width'])[records.columns[5:]].sum()
    print(totals)
    totals.to_csv(ROOT/'timing.csv')


if __name__=='__main__':
    run()
