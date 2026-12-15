"""Numerical checks of the frozen bank, timing and frequency-bin optimizer."""
import csv
import hashlib
import json
import numpy as np
from basis import (F0,F1,ROOT,DAY,DT,NT,ON,TIMES,SCALE,ROTATION,SIGMA,CENTRE,
                   parameters,iter_batches,predict,metric,projected_speed,_draws)
from overlap import (cache_ratios,arguments,endpoints,profile,score,optimum,
                     TIME_EDGES,SEED,HALFBAND,STEP,write_csv)
from velocities.model import frequency_ratio, ensemble


def brute(c,w,x,y,truth,center):
    """Check all 10,000 frequency bins, with exact finite-frequency widths."""
    grid = center+np.arange(-HALFBAND,HALFBAND,STEP)
    values = np.empty(len(grid))
    for j in range(0,len(grid),256):
        f = grid[j:j+256,None]
        # Independent endpoint formulation rather than the trapezoid identity.
        a,b = (c-.5*w)*f,(c+.5*w)*f
        d,e = (x-.5*y)*truth,(x+.5*y)*truth
        shared = np.maximum(0.,np.minimum(b,e)-np.maximum(a,d))
        cross = (shared/((b-a)*(e-d))).sum(axis=1)
        norm = np.sqrt((1/(b-a)).sum(axis=1)*(1/(e-d)).sum())
        values[j:j+len(f)] = cross/norm
    return values.max()


def extra_metadata(p):
    with (ROOT.parent/"eight/ninth_archive.csv").open(newline="",encoding="utf-8-sig") as f:
        rows = list(csv.DictReader(f))
    start = np.array([float(r["tstart"]) for r in rows])
    duration = np.array([float(r["tsamp"])*int(r["nt"]) for r in rows])
    times = start[:,None]+duration[:,None]*np.linspace(0,1,3)/DAY
    q = np.concatenate([predict(p[i:i+768],times) for i in range(0,len(p),768)])
    result = []
    for freq in (F0,F1):
        for j,r in enumerate(rows):
            rates = (q[:,j,2]-q[:,j,0])/duration[j]
            ends = rates[:,None]*np.array([freq-HALFBAND,freq+HALFBAND])
            sag = q[:,j,1]-.5*(q[:,j,0]+q[:,j,2])
            result.append(dict(ordinal=r["ordinal"],source=r["source"],center_Hz=int(freq),
                        duration_s=duration[j],rate_Hz_s=rates[0]*freq,
                        bank_min_Hz_s=ends.min(),bank_max_Hz_s=ends.max(),
                        max_sag_Hz=np.max(np.abs(sag))*(freq+HALFBAND)))
    write_csv("extra.csv",result)


def main():
    s,v = metric()
    p = parameters()
    bank = cache_ratios()
    assert np.allclose(SCALE,s,rtol=3e-6) and np.allclose(ROTATION,v,atol=3e-6)
    assert np.unique(p,axis=0).shape==p.shape
    assert np.array_equal(p[0],CENTRE)
    assert np.max(np.abs(projected_speed(_draws(p))-p[:,0]))<1e-6
    nominal = frequency_ratio(TIMES,"b")
    assert np.max(np.abs(nominal-bank[0]))*F1<1e-4
    indices,params,q = next(iter_batches(4,start=117,stop=121))
    assert np.array_equal(indices,np.arange(117,121))
    assert np.allclose(q,bank[indices],rtol=0.,atol=2e-15)
    assert predict(params,TIMES[0,0]).shape==(4,)
    assert predict(params,TIMES.reshape(2,8,3,3)).shape==(4,2,8,3,3)
    assert np.allclose(q,predict(params,TIMES.reshape(2,8,3,3)).reshape(4,48,3),rtol=0.,atol=2e-15)
    # Independent truth set, including carriers at both frequency boundaries.
    truth = frequency_ratio(TIME_EDGES,"b",draws=ensemble(12,seed=SEED+2))
    bounds = np.array([-100000,-99998,-88000,-50000,-750,-2,7,500,70000,90000,99978,99999.])
    ids = np.array([0,5,34461,0,35000,81,0,55000,14,1000,0,0])
    # Also test a case with substantial overlap near every band edge.
    mimic = frequency_ratio(TIME_EDGES,"b",draws=_draws(p[ids]))
    losses = []
    for freq in (F0,F1):
        for inject in (truth,mimic):
            args = arguments(profile(endpoints(bank[ids][:,ON,:])),
                             profile(inject),np.ones(24,dtype=bool))
            ftrue = freq+bounds
            best = optimum(*args,ftrue,freq)
            values = score(*args,best,ftrue)[:,0]
            for i,f in enumerate(ftrue):
                val = brute(*(q[i] for q in args),f,freq)
                losses.append(abs(val-values[i]))
    assert max(losses)<1e-5
    extra_metadata(p)
    info = dict(templates=len(p),projected_m_s=CENTRE[0],marginal_scales=SIGMA.tolist(),
                metric_scales=s.tolist(),rotation=v.tolist(),
                prediction_match_Hz=float(np.max(np.abs(nominal-bank[0]))*F1),
                brute_force_trials=len(losses),max_abs_snr_diff=float(max(losses)),
                parameters_float64_le_sha256=hashlib.sha256(p.astype("<f8").tobytes()).hexdigest())
    (ROOT/"checks.json").write_text(json.dumps(info,indent=2)+"\n",encoding="utf-8")
    print(info)


if __name__=="__main__":
    main()
