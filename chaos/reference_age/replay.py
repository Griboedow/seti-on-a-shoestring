"""Ageing and refreshed scattering filters on independent giant-pulse intervals."""
import sys
import hashlib
import json
import numpy as np
import pandas as pd
from cache import HERE, OLD, SCR, DATES, FREQS, TOTAL, FIRST, COUNT, CHUNKS, src, manifest
import filters as f
import reduction as prior

NAMES = ("prompt","near","blank")
PLAN = ["protocol.md","scoring.md","cache.py","filters.py","replay.py","measure.py",
        "../parallel_reference/protocol.md","../parallel_reference/read.py",
        "../parallel_reference/reduction.py","../parallel_reference/ranges.csv"]


def pin(create=False):
    items = {k:hashlib.sha256((HERE/k).read_bytes().replace(b"\r\n",b"\n")).hexdigest()
             for k in PLAN}
    p = HERE/"plan.json"
    if not p.exists() and create:
        p.write_bytes((json.dumps(items,indent=2)+"\n").encode())
    assert json.loads(p.read_text())==items


def save(name,d):
    p = HERE/(name+".csv")
    if not p.exists():
        d.to_csv(p,index=False,lineterminator="\n",float_format="%.15g")
    pd.testing.assert_frame_equal(d,pd.read_csv(p),check_dtype=False,
                                  check_exact=False,rtol=2.e-6,atol=2.e-9)


def unpack(day,frequency):
    path = SCR/f"{day}_{frequency}.npz"
    if "--raw" in sys.argv or not path.exists():
        rows,t,z = src.load(day,frequency,CHUNKS,TOTAL,offline=True)
        assert np.all(np.diff(t)>0)
        x = np.stack([z[...,prior.cut(day,k)] for k in NAMES],axis=1)
        if path.exists():
            with np.load(path) as old:
                np.testing.assert_array_equal(x,old["x"])
                np.testing.assert_array_equal(t,old["t"])
        else:
            np.savez(path,t=t,x=x)
        print(day,frequency,x.shape,"decoded",flush=True)
    with np.load(path) as data:
        return data["t"],data["x"]


def inputs(day):
    bands = [unpack(day,k) for k in FREQS]
    times = bands[0][0]
    np.testing.assert_array_equal(times,bands[1][0])
    known = pd.read_csv(OLD/"times.csv")
    np.testing.assert_allclose(times[:FIRST],known[known.mjd==day].utc_s.to_numpy(),rtol=0,atol=1.e-7)
    return times,np.stack([z for t,z in bands],axis=2)


def split(day,t):
    assert len(t)==TOTAL and (np.diff(t)>0).all()
    near = np.diff(t)<.004001
    excluded = np.zeros(len(t),bool)
    excluded[1:] |= near
    excluded[:-1] |= near
    rows = []
    for i in range(FIRST,FIRST+COUNT):
        g,r = divmod(i-FIRST,192)
        k,j = divmod(r,32)
        rows.append(dict(mjd=day,index=i,utc_s=float(t[i]),group=g,section=k,
                         train=j<24,excluded=bool(excluded[i])))
    return pd.DataFrame(rows)


def sections(tab):
    good = tab[~tab.excluded]
    for g,d in good.groupby("group"):
        for k,r in d.groupby("section"):
            tr = r[r.train]["index"].to_numpy()
            va = r[~r.train]["index"].to_numpy()
            if len(tr)<16 or len(va)<4:
                if k==0:
                    break
                continue
            yield g,k,tr,va


def process(day,t,x):
    plan = split(day,t)
    info,meta,fields = [],[],[]
    anchors = {}
    example = {}
    for g,k,tr,va in sections(plan):
        if k and g not in anchors:
            continue
        train = x[tr].astype(complex)
        test = x[va].astype(complex)
        if not example:
            example = dict(train=x[tr],test=x[va],day=day,group=g,section=k)
        h = f.matched(train)
        if k==0:
            anchors[g] = (h,tr)
        anchor,t0 = anchors[g]
        a = f.projections(test,anchor)
        b = f.projections(test,h)
        power = (abs(test)**2-1).sum(axis=-1)/np.sqrt(test.shape[-1])
        blind = f.axes(f.compress(train,h))
        axis = f.project_axis(f.compress(test,h),blind)
        draws = f.replay(train,test,h,blind,[850201,day,int(g),int(k)])
        meta.extend(dict(mjd=day,group=g,section=k,index=int(i),utc_s=t[i],
                         age=t[i]-t[t0[-1]],local=t[i]-t[tr[-1]]) for i in va)
        info.append(dict(mjd=day,group=g,section=k,n_train=len(tr),n_test=len(va),
                         train_span=float(np.ptp(t[tr])),first=t[tr[0]],last=t[tr[-1]],
                         test_span=float(np.ptp(t[va]))))
        fields.append(dict(stale=a,fresh=b,power=power,axis=axis,replay=draws))
    out = {k:np.concatenate([v[k] for v in fields]) for k in fields[0]}
    return plan,pd.DataFrame(info),pd.DataFrame(meta),out,example


def write_npz(name,data):
    p = HERE/(name+".npz")
    if not p.exists():
        np.savez_compressed(p,**data)
    with np.load(p) as old:
        assert set(old.files)==set(data)
        for k,x in data.items():
            np.testing.assert_allclose(old[k],x,rtol=2.e-6,atol=2.e-7)


def run():
    from measure import report
    pin(True)
    manifest(True)
    results = [process(day,*inputs(day)) for day in DATES]
    for i,name in enumerate(("layout","sections","events")):
        save(name,pd.concat([r[i] for r in results],ignore_index=True))
    data = {k:np.concatenate([r[3][k] for r in results]) for k in results[0][3]}
    write_npz("projections",data)
    write_npz("example",results[0][4])
    tables = report(pd.concat([r[2] for r in results],ignore_index=True),data)
    for k,d in tables.items():
        save(k,d)
        if k in ("age","forecast","signs","injections"):
            print(k,d.round(4).to_string(index=False),flush=True)


if __name__=="__main__":
    run()
