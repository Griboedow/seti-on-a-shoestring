"""Independent circular-orbit injections in a metadata-only rectangular-line model."""
import csv
import hashlib
import json
import numpy as np
from scipy.spatial import cKDTree
from basis import (ROOT, DAY, F0, F1, STEP, NT, DT, DF, KEYS, TIMES, ON,
                   iter_batches, parameters,
                   predict)
from velocities.model import ensemble, frequency_ratio

NTRUTH = 1000
SEED = 805219134
HALFBAND = 100000.
KNEAR = 32
TIME_EDGES = TIMES[ON,:1]+np.arange(NT+1)*DT/DAY
FIRST = np.arange(24)%3!=2
CACHE = ROOT/"cache"
CACHE.mkdir(exist_ok=True)


def write_csv(name, rows):
    with (ROOT/name).open("w",encoding="utf-8",newline="") as stream:
        writer = csv.DictWriter(stream,fieldnames=rows[0].keys(),lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def cache_ratios():
    """Cache only model ratios. Hash the exact prediction inputs and environment."""
    import astropy
    from astropy.utils.iers import IERS_Auto
    from astropy.utils import iers
    iers.conf.auto_download = False
    tab = IERS_Auto.open()
    h = hashlib.sha256()
    for path in [ROOT/"basis.py",ROOT.parent/"eight/headers.csv",
                 *(ROOT.parent/"velocities"/x for x in ("astrometry.csv","fit.json","model.py","core.py"))]:
        h.update(path.read_bytes())
    for col in ("MJD","UT1_UTC","PM_x","PM_y"):
        h.update(np.asarray(tab[col]).tobytes())
    h.update((np.__version__+astropy.__version__).encode())
    target = CACHE/("ratios_"+h.hexdigest()[:16]+".npy")
    if target.exists():
        return np.load(target)
    result = np.empty((len(parameters()),48,3))
    for ids,pars,q in iter_batches(384):
        result[ids] = q
    np.save(target,result)
    return result


def endpoints(q, mode="tangent"):
    """Approximate integration edges from the supplied three samples per scan."""
    x = np.arange(NT+1)/NT-.5
    y = q[...,1,None]+(q[...,2]-q[...,0])[...,None]*x
    if mode=="quadratic":
        y += 2*(q[...,2]+q[...,0]-2*q[...,1])[...,None]*x**2
    return y


def profile(edges):
    """Centers and sweep widths in multiplier units, not Hz."""
    return .5*(edges[...,1:]+edges[...,:-1]),np.abs(np.diff(edges,axis=-1))


def arguments(b, t, which):
    return tuple(x[:,which].reshape(len(x),-1) for x in (*b,*t))


def optimum(c, w, x, y, ftrue, center):
    """Best common 20 Hz frequency bin for pairs of rectangular profiles.

    Every overlap is a trapezoid as a function of frequency. Between consecutive
    knots, its slope is constant. Evaluate each interval's better lattice endpoint.
    Widths for this selection are frozen at the injected carrier. All reported
    results are recomputed at the exact selected frequency.
    """
    t = ftrue[:,None]
    w,y = np.maximum(DF,w*t),np.maximum(DF,y*t)
    delta = ((x-c)/c*t + (t-center))/STEP
    a = (w+y)/(2*c*STEP)
    b = np.abs(w-y)/(2*c*STEP)
    g = c*STEP/(w*y)
    corners = np.concatenate((delta-a,delta-b,delta+b,delta+a),axis=1)
    jumps = np.concatenate((g,-g,-g,g),axis=1)
    order = np.argsort(corners,axis=1)
    def ordered(a):
        return np.take_along_axis(a,order,axis=1)
    z = ordered(corners)
    slope = np.cumsum(ordered(jumps),axis=1)[:,:-1]
    heights = np.cumsum(np.diff(z,axis=1)*slope,axis=1)
    left = np.maximum(np.ceil(z[:,:-1]),-HALFBAND/STEP)
    right = np.minimum(np.floor(z[:,1:]),HALFBAND/STEP-1)
    k = np.where(slope>=0,right,left)
    value = heights+(k-z[:,1:])*slope
    value[left>right] = -np.inf
    idx = np.argmax(value,axis=1)
    r = np.arange(len(t))
    chosen = np.clip(k[r,idx],-HALFBAND/STEP,HALFBAND/STEP-1)
    chosen[~np.isfinite(value[r,idx])] = 0.
    return center+STEP*chosen


def score(c, w, x, y, choice, ftrue):
    trial, truth = choice[:,None],ftrue[:,None]
    # Subtract nearly equal Doppler ratios first to avoid cancellation at GHz.
    err = np.abs((x-c)*truth+c*(truth-trial))
    w,y = np.maximum(DF,w*trial),np.maximum(DF,y*truth)
    shared = np.maximum(0.,np.minimum(np.minimum(w,y),.5*(w+y)-err))
    rho = np.sum(shared/(w*y),axis=1)/np.sqrt(np.sum(1/w,axis=1)*np.sum(1/y,axis=1))
    captured = np.mean(shared/y,axis=1)
    return np.stack((rho,rho*rho,captured,np.median(err,axis=1),np.max(err,axis=1),
                     np.max(err/y,axis=1),np.mean(err/y,axis=1)),axis=1)


FIELDS = ("snr","snr_squared","power","median_abs_Hz","max_abs_Hz",
          "max_width_fraction","mean_width_fraction")


def neighbors(bank, truth, train):
    """Find a short list in projected trajectory space, without any injected frequencies."""
    ref = bank[0,ON[train]]
    q = ref[:,1]
    w = np.abs(ref[:,2]-ref[:,0])/NT/q
    weight = (np.min(w)/w)**3
    def coords(y):
        d = (y[:,train]-q)/q
        return (d-np.average(d,axis=1,weights=weight)[:,None])*np.sqrt(weight)
    tree = cKDTree(coords(bank[:,ON,1]))
    return tree.query(coords(truth[:,:,NT//2]),k=KNEAR)[1]


def choose(bank, truth, ids, train, freq, ftrue, mode, chunk=256):
    """Select a legal orbit/bin pair per noiseless injection, restricting to ids."""
    n,k = ids.shape
    x = np.repeat(np.arange(n),k)
    rows = ids.ravel()
    chosen = np.empty(len(rows))
    rho = np.empty(len(rows))
    for i in range(0,len(rows),chunk):
        p = slice(i,i+chunk)
        b = profile(endpoints(bank[rows[p]][:,ON,:],mode))
        t = profile(truth[x[p]])
        args = arguments(b,t,train)
        f = ftrue[x[p]]
        c = optimum(*args,f,freq)
        chosen[p] = c
        rho[p] = score(*args,c,f)[:,0]
    best = np.argmax(rho.reshape(n,k),axis=1)
    pick = np.arange(n)*k+best
    return rows[pick],chosen[pick],best


def statistics(scores):
    averages = {}
    for label,values in zip(FIELDS,scores.T):
        averages[label] = {f"p{p:02d}":float(np.percentile(values,p)) for p in (5,16,50,84,95)}
        averages[label]["mean"] = float(np.mean(values))
    averages["all_below_half_width"] = float(np.mean(scores[:,5]<.5))
    averages["snr_at_least_0p8"] = float(np.mean(scores[:,0]>=.8))
    averages["snr_zero"] = float(np.mean(scores[:,0]==0.))
    return averages


def ninth(selection, draws, freq, ftrue):
    """Only the HIP114622 metadata row from the extra date. No refitting."""
    with (ROOT.parent/"eight/ninth_archive.csv").open(newline="",encoding="utf-8-sig") as file:
        row, = [r for r in csv.DictReader(file) if r["source"].upper()=="HIP114622"]
    nt,dt = int(row["nt"]),float(row["tsamp"])
    assert nt==31 and np.isclose(dt,17.986224128)
    starts = float(row["tstart"])
    t = starts+np.arange(nt+1)*dt/DAY
    truth = frequency_ratio(t,"b",draws=draws)
    idx,f,_ = selection
    q = predict(parameters()[idx],starts+np.array([0.,.5,1.])*nt*dt/DAY)
    template = q[:,1,None]+(q[:,2]-q[:,0])[:,None]*(np.arange(nt+1)/nt-.5)
    assert np.min(np.abs(np.diff(truth,axis=1)))*freq > -1e6*float(row["foff"])
    scores = score(*profile(template),*profile(truth),f,ftrue)
    return statistics(scores)


def summarize(bank, truth, freq, ftrue, selection, subset, method, mode, append):
    orbit, frequency, order = selection
    b = profile(endpoints(bank[orbit][:,ON,:],mode))
    t = profile(truth)
    for name,which in subset:
        scores = score(*arguments(b,t,which),frequency,ftrue)
        averages = statistics(scores)
        averages["rank_above_16"] = float(np.mean(order>=16))
        averages["rank_32"] = float(np.mean(order==31))
        averages["abs_offset_Hz"] = np.percentile(np.abs(frequency-ftrue),[50,95]).tolist()
        append[f"{method}_{name}"] = averages
        print(int(freq),method,name,
              np.percentile(scores,[5,50,95],axis=0).round(3).tolist(),
              "best rank >16",averages["rank_above_16"],flush=True)


def drifts(bank, truth):
    rows = []
    for freq in (F0,F1):
        rate = (bank[:,:,2]-bank[:,:,0])/(DT*NT)
        sag = bank[:,:,1]-.5*(bank[:,:,0]+bank[:,:,2])
        for j,key in enumerate(KEYS):
            ends = rate[:,j,None]*np.array([freq-HALFBAND,freq+HALFBAND])
            r = rate[0,j]*freq
            max_sag = np.max(np.abs(sag[:,j]))*(freq+HALFBAND)
            rows.append(dict(key=key,on=int(j%2==0),center_Hz=int(freq),
                rate_Hz_s=round(r,8),bank_min_Hz_s=round(ends.min(),8),bank_max_Hz_s=round(ends.max(),8),
                nominal_width_Hz=round(abs(r)*DT,6),min_width_Hz=round(np.min(np.abs(ends))*DT,6),
                max_width_Hz=round(np.max(np.abs(ends))*DT,6),max_sag_Hz=round(max_sag,6),
                max_rate_change_Hz_s=round(8*max_sag/(NT*DT),8)))
    write_csv("drift.csv",rows)
    summary = {}
    for freq in (F0,F1):
        q = truth[:,:,[0,NT//2,NT]]
        summary[int(freq)] = {m:float(np.max(np.abs(endpoints(q,m)-truth))*freq)
                              for m in ("tangent","quadratic")}
    return summary


def main():
    bank = cache_ratios()
    draws = ensemble(NTRUTH,seed=SEED,solution="nominal")
    truth = frequency_ratio(TIME_EDGES,"b",draws=draws)
    # This is separate from the design seed and the velocity ensemble RNG.
    offset = np.random.default_rng(SEED+1).uniform(-HALFBAND,HALFBAND,len(truth))
    all_scans = np.ones(24,dtype=bool)
    near = neighbors(bank,truth,all_scans)
    early = neighbors(bank,truth,FIRST)
    one = np.zeros((len(offset),1),dtype=int)
    result = dict(ensemble_size=NTRUTH,seed=SEED,nearest=KNEAR,ntemplates=len(bank),
                  within_scan_max_error_Hz=drifts(bank,truth),bands={})
    for freq in (F0,F1):
        ftrue = freq+offset
        out = {}
        for name,candidates,train,mode in [
            ("nominal",one,all_scans,"tangent"),("bank",near,all_scans,"tangent"),
            ("nominal_split",one,FIRST,"tangent"),("bank_split",early,FIRST,"tangent")]:
            picked = choose(bank,truth,candidates,train,freq,ftrue,mode)
            subset = [("training",FIRST),("heldout",~FIRST)] if train is FIRST else [("all",all_scans)]
            summarize(bank,truth,freq,ftrue,picked,subset,name,mode,out)
            if train is FIRST:
                out[name+"_ninth"] = ninth(picked,draws,freq,ftrue)
            if name=="bank":
                summarize(bank,truth,freq,ftrue,picked,subset,"same_bank_quadratic","quadratic",out)
        result["bands"][int(freq)] = out
    (ROOT/"overlap.json").write_text(json.dumps(result,indent=2)+"\n",encoding="utf-8")


if __name__=="__main__":
    main()
