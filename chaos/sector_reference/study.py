"""Fixed-order audits, blind grid acquisition and propagation through measured phase errors."""
import hashlib
import json
import sys
import numpy as np
import pandas as pd

from angles import HERE,N,ORDER,TRAIN,TAU,sources,scan,evaluate,variance

LINK = HERE.parent/"spatial_phase"
sys.path.insert(0,str(LINK))
from source import SAMPLE, MODES, STATIONS
from reference import grid
sys.path.pop(0)
NOISE = (0,3,6,12)


def pin(name,files,create=False):
    rec = {k:hashlib.sha256((HERE/k).read_bytes().replace(b"\r\n",b"\n")).hexdigest()
           for k in files}
    p = HERE/(name+".json")
    if create and not p.exists():
        p.write_bytes((json.dumps(rec,indent=2,sort_keys=True)+"\n").encode())
    assert json.loads(p.read_text())==rec


def plan(create=False):
    pin("plan",["protocol.md","limits.md","angles.py","study.py","../spatial_phase/source.py",
                "../spatial_phase/reference.py","../spatial_phase/pair_lock.json"],create)


def lock(create=False):
    pin("record_lock",["plan.json","models.csv","uncertainty.csv","data.csv","replays.csv"],create)


def save(name,t,create=False):
    df = pd.DataFrame(t)
    f = HERE/(name+".csv")
    if create and not f.exists():
        df.to_csv(f,index=False,float_format="%.13g",lineterminator="\n")
    pd.testing.assert_frame_equal(df,pd.read_csv(f),check_dtype=False,
                                  check_exact=False,atol=2.e-10,rtol=2.e-10)
    return df


def statistics(y,k,alpha,m):
    r = scan(y)
    stats = evaluate(y,k,alpha,m,r)
    stats["reverse"] = scan(y[:,::-1])["live"]>0
    return {name:int(np.sum(z)) if z.dtype==bool else np.median(z) for name,z in stats.items()}


def model(m):
    for name,y,k,a,z in sources(m):
        for deg in NOISE:
            yield dict(m=m,mode=name,deg=deg,n=N,**statistics(y+z*np.deg2rad(deg),k,a,m))


def sky():
    with np.load(SAMPLE,allow_pickle=False) as f:
        v = f["symbols"]
    p = grid(v[0,0,0])
    measured,checks = [],[]
    schedule = list(sources(8))
    for g,j,b in np.ndindex(2,2,3):
        q = v[g,j,b]
        t = q/abs(q)*p.conj()
        theta = np.angle(t*np.exp(-1j*np.angle(t[:TRAIN].mean())))
        key = dict(layout=g+1,surface=MODES[j],offset=STATIONS[b])
        original = np.angle(q)[None]
        raw = scan(original)
        measured.append(dict(**key,order=raw["pick"].item(),live=raw["live"].item(),
                             reverse=scan(original[:,::-1])["live"].item(),
                             candidates=raw["count"].item(),rms_deg=np.rad2deg(np.mean(theta**2)**.5)))
        for name,y,k,a,_ in schedule:
            checks.append(dict(**key,mode=name,n=N,**statistics(y+theta,k,a,8)))
    return measured,checks


def uncertainty():
    for m in ORDER:
        for deg in NOISE[1:]:
            rng = np.random.default_rng([88413,m,deg])
            sigma = np.deg2rad(deg)
            z = rng.normal(0,m*sigma,size=(4096,TRAIN))
            mean = np.exp(1j*(2*z[:,:-1]-z[:,1:])).mean(axis=1)
            theory = variance(m,sigma,TRAIN-1)
            rho = np.exp(-2.5*(m*sigma)**2)
            observed = np.mean(abs(mean-rho)**2)
            delta = TAU*.02
            bound = min(1.,theory/(rho*np.sin(delta))**2)
            yield dict(m=m,deg=deg,theory=theory,observed=observed,ratio=observed/theory,
                       mean=rho,axis_bound=bound,exceed=np.mean(abs(np.angle(mean))>=delta))


def run(create=False,raw=False):
    plan()
    sys.stdout.flush()
    save("uncertainty",list(uncertainty()),create)
    out = []
    for m in ORDER:
        out.extend(model(m))
        print("Finished order",m,flush=True)
    f = save("models",out,create)
    print(f[f["mode"]=="double"].round(4).to_string(index=False),flush=True)
    if raw or create:
        real,sim = sky()
        a = save("data",real,create)
        b = save("replays",sim,create)
        print(a.round(3).to_string(index=False))
        print(b[b["mode"]=="double"].round(3).to_string(index=False))
    lock(create)


if __name__=="__main__":
    if "--lock" in sys.argv:
        plan(True)
    else:
        run("--create" in sys.argv,"--raw" in sys.argv)
