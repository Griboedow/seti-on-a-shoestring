"""Transfer the pilot back in time for a separate, fixed feed-rotation sign audit."""
import json
import numpy as np
from acquire import (HERE, ROOT, LENGTH, RECORD, START, STRIDE, groups, read, fetch, check_header,
                     record, seal, calibrate, segments)
from continuum import apply, field, midpoint, rms, table, RESULTS

PRE = {"early_on": (6665,3,19*3600+18*60+59.125),
       "early_off": (11173,4,19*3600+30*60+59.125)}
STATIONS = (1,2,3,5,6,7,8)
BL = [256*i+j for i in STATIONS for j in STATIONS if j>=i]
TEST = ["results_lock.json","orientation.md","orientation.py"]
OUT = ["orientation_plan.json","orientation.csv"]
OUT += [s+ext for s in PRE for ext in (".npz","_ranges.json")]


def earlier(key,online,raw):
    row,source,epoch = PRE[key]
    recs = [segments("polar")[0]]
    for i in range(0,64,16):
        recs.append(dict(name=f"{key}_{i:03}.bin",url=ROOT+"1",
                         start=START+(row-1+i*len(BL))*STRIDE,
                         length=16*len(BL)*STRIDE,total=LENGTH))
    path = HERE/(key+".npz")
    if online or raw:
        check_header(fetch(recs[0],online))
        tags,vis = [],[]
        for n,r in enumerate(recs[1:]):
            x = np.frombuffer(fetch(r,online),dtype=RECORD).reshape(16,28)
            assert np.all(x["sec"]==4) and np.all(x["freq"]==1) and np.all(x["src"]==source)
            assert np.all(x["bl"]==BL) and np.all(x["uvw"][:,[0,7]]==0)
            t = ((x["day"]-2453893.5)+x["time"])*86400
            assert np.all(abs(t-(epoch+4*(16*n+np.arange(16)))[:,None])<.0001)
            tags.append(t[:,[0,7]])
            vis.append(x["vis"][:,[0,7],32:480].astype(np.float32))
            if online:
                print(key,n+1,"/ 4",flush=True)
        measured = groups(np.concatenate(tags),np.concatenate(vis))
        if online and not path.exists():
            np.savez_compressed(path,**measured)
        if online:
            record(key+"_ranges.json",recs)
    saved = json.loads((HERE/(key+"_ranges.json")).read_text())
    for item,r in zip(saved,recs,strict=True):
        if not (online or raw):
            assert len(item.pop("sha256"))==64
        assert item==r
    with np.load(path) as a:
        d = dict(a)
    assert d["times"].shape==(64,2) and d["valid"].shape==(64,2)
    assert np.all(abs(d["times"]-(epoch+4*np.arange(64))[:,None])<.0001)
    assert d["products"].shape==(64,2,16,4) and np.isfinite(d["products"]).all()
    if online or raw:
        for k in d:
            np.testing.assert_array_equal(d[k],measured[k])
    return d


def check(online=False,raw=False):
    seal("results_lock.json",RESULTS)
    seal("orientation_plan.json",TEST,online)
    info,zero,rotation = calibrate(read("polar"),read("null"))
    assert info["qualified"]
    on,off = [apply(earlier(key,online,raw),zero,rotation) for key in PRE]
    delta = 2*(field(PRE["early_on"][2]+126)-field(midpoint("polar")))
    rows = []
    use = np.arange(64)%4!=2
    for j,name in enumerate(("JB","WB")):
        x = on[j,use & np.isfinite(on[j])]
        b = off[j,use & np.isfinite(off[j])]
        z = np.mean(x) if len(x) else 0j
        ratio = abs(z)/rms(b) if len(b) and rms(b) else 0
        err = np.rad2deg(np.angle(z*np.exp(-1j*delta[j])))
        old = np.rad2deg(np.angle(z*np.exp(1j*delta[j])))
        ok = min(len(x),len(b))>=45 and ratio>=5 and abs(err)<=20 and (j==1 or abs(old)>20)
        rows.append(dict(site=name,count=len(x),control_count=len(b),ratio=ratio,
                         observed_deg=np.rad2deg(np.angle(z)),expected_deg=np.rad2deg(delta[j]),
                         error_deg=err,original_error_deg=old,meets_criteria=bool(ok)))
    table("orientation.csv",rows,online)
    seal("orientation_lock.json",OUT,online)
    return rows


if __name__=="__main__":
    print(check(online=True))
