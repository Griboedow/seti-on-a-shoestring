"""Run pre-detrending beam injections on the early survey cache, one host at a time."""
from collections import defaultdict
import hashlib
import json
from pathlib import Path
import time
import sys
import numpy as np
import pandas as pd
from geometry import (ROOT,CACHE,HOSTS,SURVEY,survey,read_early,objects,write,stable,
                      adjoint,check_adjoint,combine,powers,sample)
from beams import nominal,variants,episode_draws,integer_test


def diagnostic(q):
    base,scale = survey.residual(q)
    ok = q.good
    level = np.median(q.fields["PDCSAP_FLUX"][ok]) if ok.any() else np.nan
    ok = ok&(q.fields["SAP_FLUX"]>0)&np.isfinite(q.fields["SAP_BKG"])
    background = np.median(q.fields["SAP_BKG"][ok]/q.fields["SAP_FLUX"][ok]) if ok.any() else np.nan
    return base,scale,level,background


def unclipped(q,extra=0.):
    raw = q.fields["PDCSAP_FLUX"]+extra
    raw[~q.good] = np.nan
    smooth = pd.Series(raw).rolling(49,center=True,min_periods=7).median().to_numpy()
    return np.nan_to_num(raw-smooth)


def passed(d):
    return bool(d["eligible"] and d["rank"]<=.005 and d["score"]>0 and
                d["direct"]>0 and d["positive"]>=4)


def run_host(record):
    kic = int(record.kic)
    planets = objects(kic)
    a, = [x for x in planets if x.kepoi_name==record.src]
    b, = [x for x in planets if x.kepoi_name==record.dst]
    radius = np.median([p.koi_srad for p in planets])
    data = read_early(kic)
    meta = [diagnostic(q) for q in data]
    reference = np.nanmedian([1e6*sc/f for _,sc,f,_ in meta if np.isfinite(sc) and f>0])
    background = np.nanmedian([v[-1] for v in meta])
    refppm = 6*record.noise_norm/record.usable_w2*reference
    if not np.isfinite(refppm) or refppm<=0:
        raise ValueError(f"No valid relative scale at {kic}")
    model = [(q,nominal(q.t,a,b)) for q in data]
    draws = episode_draws(kic,a,b,model)
    lo,hi = data[0].t.min(),data[-1].t.max()
    totals = defaultdict(survey.Total)
    factors = defaultdict(lambda:np.zeros(8))
    actual = 0.
    filled = 0.
    strong_limit = 0.
    for (q,w),(base,scale,level,_) in zip(model,meta):
        valid = np.isfinite(base)
        h = adjoint(q.t,valid,w,a.koi_period,b.koi_period)
        actual += powers(h[0])
        check_adjoint(q.t,base,w,h,a.koi_period,b.koi_period)
        coeff = combine(h)
        # Diagnostic of saturation in a strictly median high-pass filter.
        # If a hypothetical beam dominates all measured flux variations,
        # its unscaled pre-clipping residual tends to w - median(w).
        masked = np.where(q.good,w,np.nan)
        med_w = pd.Series(masked).rolling(49,center=True,min_periods=7).median().to_numpy()
        filled += powers(h[0][med_w>0])
        strong_limit += coeff@np.nan_to_num(w-med_w)
        rot = survey.offsets(q)
        d0 = unclipped(q)
        normalized = np.nan_to_num(base)
        if valid.any():
            assert np.isfinite(level) and level>0 and np.isfinite(scale)
            assert np.max(np.abs(np.clip(d0[valid]/scale,-5.,5.)-base[valid]))<1e-10
        for label,beam in variants(q,a,b,w,draws[q.number],lo,hi,radius):
            ppm = float(label[4:]) if label.startswith("ppm_") else refppm
            if label=="none":
                ppm = 0.
            extra = ppm*1e-6*level*beam if valid.any() else np.zeros(len(base))
            if label=="none" or not valid.any():
                f = base
            else:
                f,_ = survey.residual(q,extra=extra)
            assert np.array_equal(np.isfinite(f),valid)
            c,_ = survey.corners(q.t,f,a.koi_period,b.koi_period)
            totals[label].add(q,w,c,rot)
            if not valid.any():
                continue
            delta = np.nan_to_num(f)-normalized
            denom = powers(h[0])*ppm*1e-6*level/scale
            # Reconstruct the direct response before and after the median
            # for the physical amplitude ladder and the fixed stress reference.
            med = np.nan
            if label=="reference" or label.startswith("ppm_"):
                med = coeff@(unclipped(q,extra)-d0)/scale
            factors[label] += np.array([denom,h[0]@extra/scale,coeff@extra/scale,
                                       med,h[0]@delta,coeff@delta,powers(beam[valid]),
                                       powers(beam[h[0]>0])])
    assert np.isclose(record.usable_w2,actual,rtol=1e-8)
    base,_ = totals["none"].finish()
    assert base["eligible"] and np.isclose(base["weight2"],actual)
    rows = []
    for label,total in totals.items():
        d,_ = total.finish()
        ppm = float(label[4:]) if label.startswith("ppm_") else refppm
        if label=="none":
            ppm = 0.
        den,initial,diff,med,direct,after,avail,overlap = factors[label]
        assert d["eligible"] and np.isclose(d["weight2"],actual)
        assert abs((d["score"]-base["score"])*np.sqrt(actual)-after)<1e-6
        if not den:
            den = np.nan
        rows.append(dict(kic=kic,src=record.src,dst=record.dst,scenario=label,ppm=ppm,
                         noise_ppm=reference,background_ratio=background,
                         usable_w2=actual,median_occupied=filled/actual,
                         strong_unclipped=strong_limit/actual,
                         beam_w2=avail,coincident_w2=overlap,
                         isolated=initial/den,linear=diff/den,after_median=med/den,
                         direct=direct/den,net=after/den,delta_z=d["z"]-base["z"],
                         passed=int(passed(d))))
    contrast = integer_test(a,b,[(q,np.isfinite(v[0])) for q,v in zip(data,meta)])
    return rows,contrast


def calculate(d):
    fingerprint = hashlib.sha256()
    for path in [Path(__file__),ROOT/"beams.py",ROOT/"geometry.py",SURVEY/"model.py",
                 SURVEY/"planets.csv",SURVEY/"mask.csv"]:
        fingerprint.update(path.read_bytes().replace(b"\r\n",b"\n"))
    base = CACHE/("injections_"+fingerprint.hexdigest()[:14])
    base.mkdir(exist_ok=True)
    records,contrasts = [],[]
    for i,r in enumerate(d.itertuples(),1):
        m = survey.SCR/str(r.kic)/"early.json"
        digest = hashlib.sha256(m.read_bytes()).hexdigest()[:10]
        target = base/f"{r.kic}_{r.src}_{r.dst}_{digest}.json"
        if not target.is_file():
            t = time.perf_counter()
            rows,control = run_host(r)
            temp = target.with_suffix(".tmp")
            temp.write_text(json.dumps([json.loads(pd.DataFrame(v).to_json(orient="records",
                                      double_precision=14)) for v in (rows,control)]))
            temp.replace(target)
            print(i,r.kic,"elapsed",round(time.perf_counter()-t,2),flush=True)
        a,b = json.loads(target.read_text())
        records.extend(a)
        contrasts.extend(b)
    return pd.DataFrame(records),pd.DataFrame(contrasts)


def main():
    if "--partial" in sys.argv:
        # Only the first 96 hashes in the entire host catalogue can be run
        # while data arrive without knowing eligibility for the rest.
        name = sys.argv[sys.argv.index("--partial")+1]
        keep = set(sorted(HOSTS,key=lambda k:stable(k))[:96])
        rows = []
        for f in (CACHE/name).glob("*.json"):
            if int(f.stem.split("_")[0]) in keep:
                rows.extend(json.loads(f.read_text()))
        if rows:
            calculate(sample(pd.DataFrame(rows)))
        return
    chosen = pd.read_csv(ROOT/"sample.csv")
    simulations,detuned = calculate(chosen)
    assert len(simulations)==len(chosen)*25 and len(detuned)==len(chosen)*5
    write(simulations,"injections.csv")
    write(detuned,"detuning.csv")


if __name__=="__main__":
    main()
