"""Two new epochs with separate acquisition and exact same-scan sample counts."""
from concurrent.futures import ThreadPoolExecutor
import json
import sys
import numpy as np
import pandas as pd
from resolve import HERE, pin, save, resolve, check, INPUT
sys.path.insert(0,str(HERE.parent/"signed_echo"))
import data as echo
v = echo.v
SCR = HERE/"scratch"
echo.SCR = SCR
SCANS = ["A","B"]
STRETCHES = {"fit":32,"near":64,"late":96}
LINES = ["1665","1667"]
PLAN = ["design.json","observations.py","sensitivity.csv","../signed_echo/data.py",
        "../masers/voltage.py","../masers/A_lines.csv","../masers/B_lines.csv"]
LOCK = ["plan.json","forecast.json"]+[
    f"{scan}_fit{suffix}" for scan in SCANS for suffix in (".npz","_ranges.csv")]


def jobs(scan,stretch):
    for k in range(STRETCHES[stretch],STRETCHES[stretch]+16):
        for ch in (-1,7):
            desc = v.spec(scan,3,k,ch)
            yield dict(stage=("fit" if scan=="A" else "far"),field="W3OH",
                       file_id=desc["file_id"],node=3,block=k,channel=ch,
                       first=desc["start"],last=desc["end"],url=desc["url"],file_md5=desc["file_md5"])


def reduce(scan,stretch):
    values = []
    for r in jobs(scan,stretch):
        if r["channel"]==7:
            x = np.fromfile(echo.path(r),dtype=np.int8).reshape(v.N,2,2).astype(np.float32)
            values.append(x[...,0]+1j*x[...,1])
    out = {}
    for line in LINES:
        _,node,ch,f = echo.point("W"+line, "fit" if scan=="A" else "far")
        assert node==3 and ch==7
        out[line] = np.concatenate([echo.mix(x,f) for x in values],axis=2)
        assert out[line].shape==(3,2,8192)
    return out


def load(scan,stretch):
    with np.load(HERE/f"{scan}_{stretch}.npz") as f:
        return {key:f[key] for key in LINES}


def get(scan,stretch,offline=False):
    pin("design.json",INPUT)
    pin("plan.json",PLAN,stretch=="fit")
    if stretch!="fit":
        pin("lock.json",LOCK)
    SCR.mkdir(parents=True,exist_ok=True)
    with ThreadPoolExecutor(max_workers=4) as pool:
        rows = list(pool.map(lambda j:echo.download(j,offline),jobs(scan,stretch)))
    save(f"{scan}_{stretch}_ranges",pd.DataFrame(rows))
    reduced = reduce(scan,stretch)
    f = HERE/f"{scan}_{stretch}.npz"
    if not f.exists():
        np.savez_compressed(f,**reduced)
    for k,x in load(scan,stretch).items():
        np.testing.assert_allclose(x,reduced[k],rtol=1.e-6,atol=2.e-5)
    print(scan,stretch,len(rows),flush=True)


def fit():
    p = HERE/"forecast.json"
    models = {scan:resolve(load(scan,"fit")) for scan in SCANS}
    if not p.exists():
        p.write_bytes((json.dumps(models,indent=2)+"\n").encode())
    pin("lock.json",LOCK,True)
    check_models(models,json.loads(p.read_text()))
    return models


def check_models(a,b):
    if isinstance(a,dict):
        assert a.keys()==b.keys()
        for k in a:
            check_models(a[k],b[k])
    else:
        np.testing.assert_allclose(a,b,rtol=2.e-6,atol=1.e-9)


def evaluate():
    pin("design.json",INPUT)
    pin("plan.json",PLAN)
    pin("lock.json",LOCK)
    forecasts = json.loads((HERE/"forecast.json").read_text())
    rows,shifts = [],[]
    for scan in SCANS:
        for stretch,b in STRETCHES.items():
            n = (b-STRETCHES["fit"])*v.N//1024
            seed = None if stretch=="fit" else [31427,ord(scan),b]
            r,null = check(load(scan,stretch),forecasts[scan]["chosen"],n,seed=seed)
            rows.append(dict(scan=scan,stretch=stretch,**r))
            shifts.extend(dict(scan=scan,stretch=stretch,**x) for x in null)
    return pd.DataFrame(rows),pd.DataFrame(shifts)


if __name__=="__main__":
    if "fit" in sys.argv:
        for scan in SCANS:
            get(scan,"fit")
        for scan,z in fit().items():
            print(scan,z["chosen"],flush=True)
    if "check" in sys.argv:
        for scan in SCANS:
            for stretch in ("near","late"):
                get(scan,stretch)
        rows,null = evaluate()
        save("measurements",rows)
        save("shifts",null)
        print(rows.round(4).to_string(index=False),flush=True)
