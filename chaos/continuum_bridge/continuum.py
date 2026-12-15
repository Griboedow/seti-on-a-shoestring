"""Fixed passband and polarization response on a second EVN direction."""
import csv
import json
from pathlib import Path
import sys
import numpy as np
from acquire import HERE, WINDOWS, PLAN, PILOT, calibrate, normalize, read, record, seal

sys.path.insert(0,str(HERE.parent/"gap_bridge"))
from receiver import evaluate, support
from experiment import models, pump

LENGTH, CUT, KEEP = 2048, 1920, np.arange(128)%4!=2
TEST = ["pilot_lock.json","continuum.py"]
RESULTS = ["implementation.json","coverage.csv","phase.csv","trials.csv","scores.csv","checks.json"]
RESULTS += [s+ext for s in ("on_A","on_B","off_A","off_B") for ext in (".npz","_ranges.json")]


def midpoint(s):
    return WINDOWS[s][4]+2*(WINDOWS[s][2]-1)


def field(seconds):
    # Parallactic angles at the alt-azimuth JB and equatorial WB.
    x,y,z = 3822625.9296,-154105.4893,5086486.1278
    longitude = np.rad2deg(np.arctan2(y,x))
    latitude = np.arctan2(z,np.hypot(x,y)*(1-.00669438))
    dec = np.deg2rad(30.51103)
    days = 2453893.5-2451545.0+(seconds+.2)/86400
    ha = np.deg2rad((280.46061837+360.98564736629*days)%360+longitude+157.21174)
    pa = np.arctan2(np.sin(ha),np.tan(latitude)*np.cos(dec)-np.sin(dec)*np.cos(ha))
    return np.array([pa,0.])


def rms(x):
    return np.sqrt(np.mean(abs(x)**2)) if x.size else np.nan


def apply(d,offset,alignment):
    return ((normalize(d)-offset)*alignment).mean(axis=-1).T


def grid(stages,x,y):
    # The second source has a different time separation. Preserve within-scan order.
    target = np.full((2,LENGTH),np.nan+1j*np.nan)
    comp = np.full_like(target,np.nan+1j*np.nan)
    for s,k in zip(stages,(0,CUT)):
        target[:,k:k+128] = x[s]
        comp[:,k:k+128] = y[s]
    return target,comp


def traces(d,subtract):
    cal,leak,alignment = calibrate(d["polar"],d["null"])
    offset = leak if subtract else 0
    z = {s:apply(v,offset,alignment) for s,v in d.items()}
    w = ("A","B")
    x = {s:z["on_"+s] for s in w}
    y = {s:z["off_"+s] for s in w}
    target,comp = grid(w,x,y)
    assert abs(WINDOWS["on_B"][4]-WINDOWS["on_A"][4]-4*CUT)<1e-8
    cutoff = 5*np.sqrt(np.nanmean(abs(comp)**2,axis=1)/2)
    valid = np.isfinite(target).all(axis=0) & (abs(target)>0).all(axis=0)
    good = valid & (abs(target)>=cutoff[:,None]).all(axis=0)
    checks = []
    for s in w:
        expected = -2*(field(midpoint("on_"+s))-field(midpoint("polar")))
        for j,name in enumerate(("JB","WB")):
            signal = x[s][j,KEEP & np.isfinite(x[s][j])]
            blank = y[s][j,KEEP & np.isfinite(y[s][j])]
            mean = np.mean(signal) if len(signal) else 0j
            error = np.angle(mean*np.exp(-1j*expected[j]))
            rev = np.angle(mean*np.exp(1j*expected[j]))
            ratio = abs(mean)/rms(blank) if len(blank) and rms(blank) else 0
            checks.append(dict(mode="corrected" if subtract else "raw",part=s,site=name,
                               target_count=len(signal),control_count=len(blank),cutoff=cutoff[j],
                               target_mean_abs=abs(mean),comparison_rms=rms(blank),ratio=ratio,
                               observed_deg=np.rad2deg(np.angle(mean)),expected_deg=np.rad2deg(expected[j]),
                               error_deg=np.rad2deg(error),reversed_error_deg=np.rad2deg(rev),
                               leakage=bool(min(len(signal),len(blank))>=90 and ratio>=5),
                               rotation=bool(len(signal)>0 and abs(np.rad2deg(error))<=20)))
    exposure = all(p["core"] for _,p in support(good,CUT))
    qualified = cal["qualified"] and exposure and all(z["leakage"] and z["rotation"] for z in checks)
    return dict(target=target,comp=comp,mask=good,valid=valid,checks=checks,
                qualified=bool(subtract and qualified),coverage=exposure)


def compute(d):
    corrected = traces(d,True)
    raw = traces(d,False)
    tracks = {"corrected":(corrected,corrected["mask"]),"raw":(raw,raw["mask"])}
    if not (corrected["coverage"] and raw["coverage"]):
        tracks["valid_only"] = (corrected,corrected["valid"])
    rows, results, metrics = [], [], []
    def test(name,source,kind,v,mask):
        outcome,stat = evaluate(v,mask,CUT)
        n = len(v) if v.ndim==3 else 1
        results.append(dict(track=name,source=source,model=kind,trials=n,
                            **{k:None if val is None else int(val.sum()) for k,val in outcome.items()}))
        for half,group in zip(("A","B"),stat):
            metrics.append(dict(track=name,source=source,model=kind,half=half,
                                **{k:np.median(val) if np.isfinite(val).all() else None
                                   for k,val in group.items()}))
    for name,(source,mask) in tracks.items():
        for key in ("target","comp"):
            z = source[key]
            # Nulls use the on-source mask where corresponding comparison data exist.
            keep = mask & np.isfinite(z).all(axis=0) & (abs(z)>0).all(axis=0)
            q = np.angle(z)
            for part,(sets,info) in zip(("A","B"),support(keep,CUT)):
                t = sets["packets"]
                r = 2*q[:,t]-3*q[:,t+1]+q[:,t+3]
                scatter = [rms(np.rad2deg(np.angle(np.exp(1j*u)))) if len(u) else None for u in r]
                rows.append(dict(track=name,source=key,part=part,**info,jb_deg=scatter[0],wb_deg=scatter[1]))
            test(name,key,"sky",q,keep)
            for kind,angle in models(LENGTH,3509):
                test(name,key,kind,q+angle,keep)
            test(name,key,"pump",q+pump()[:LENGTH],keep)
    def sky(key):
        return next(v["primary"] for v in results
                    if v["track"]=="corrected" and v["source"]==key and v["model"]=="sky")
    summary = dict(pilot_qualified=calibrate(d["polar"],d["null"])[0]["qualified"],
                   exposure=corrected["coverage"],raw_exposure=raw["coverage"],
                   leakage=all(t["leakage"] for t in corrected["checks"]),
                   rotation=all(t["rotation"] for t in corrected["checks"]),
                   qualified=corrected["qualified"],native=sky("target"),comparison=sky("comp"),
                   sky_lead=corrected["qualified"] and sky("target")==1 and sky("comp")==0)
    return summary,rows,corrected["checks"]+raw["checks"],results,metrics


def table(name,rows,create):
    path = HERE/name
    if create and not path.exists():
        with path.open("w",newline="") as fp:
            wr = csv.DictWriter(fp,fieldnames=list(rows[0]),lineterminator="\n")
            wr.writeheader()
            wr.writerows(rows)
    with path.open() as fp:
        for x,y in zip(csv.DictReader(fp),rows,strict=True):
            assert list(x)==list(y)
            for k,v in y.items():
                if isinstance(v,(float,np.floating)):
                    np.testing.assert_allclose(float(x[k]),v,rtol=2e-9,atol=2e-9)
                else:
                    assert x[k]==("" if v is None else str(v))


def run(online=False,raw=False):
    seal("calibration_plan.json",PLAN)
    seal("pilot_lock.json",PILOT)
    d = {s:read(s,raw=raw) for s in ("polar","null")}
    actual = calibrate(d["polar"],d["null"])[0]
    stored = json.loads((HERE/"pilot.json").read_text())
    np.testing.assert_allclose(actual.pop("aligned"),stored.pop("aligned"))
    assert actual==stored
    seal("implementation.json",TEST,online)
    for s in ("off_A","off_B","on_A","on_B"):
        d[s] = read(s,online,raw)
    summary,*tables = compute(d)
    if online:
        record("checks.json",summary)
    assert summary==json.loads((HERE/"checks.json").read_text())
    for name,rows in zip(RESULTS[1:5],tables,strict=True):
        table(name,rows,online)
    seal("results_lock.json",RESULTS,online)
    return d,summary


if __name__=="__main__":
    print(run(online=True)[1])
