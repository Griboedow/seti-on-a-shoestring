"""One pilot-free frame per eight chronological indices, with matched controls."""
import hashlib
import json
import sys
import numpy as np
import pandas as pd
from get_ranges import HERE, BASE, SCR, FIRST, COUNT, CHUNKS, TOTAL, DATES, FREQS, src, extend
import receiver as rx
import reduction as prior

PLAN = ["protocol.md","receiver.py","evaluate.py","get_ranges.py","../reference_age/cache.py",
        "../reference_age/ranges.csv","../parallel_reference/read.py","../parallel_reference/reduction.py"]
METHODS = ("simple","joint","trace")


def pin(create=False):
    d = {k:hashlib.sha256((HERE/k).read_bytes().replace(b"\r\n",b"\n")).hexdigest()
         for k in PLAN}
    p = HERE/"plan.json"
    if not p.exists() and create:
        p.write_bytes((json.dumps(d,indent=2)+"\n").encode())
    assert json.loads(p.read_text())==d


def save(name,table):
    path = HERE/(name+".csv")
    if not path.exists():
        table.to_csv(path,index=False,lineterminator="\n",float_format="%.15g")
    pd.testing.assert_frame_equal(table,pd.read_csv(path),check_exact=False,
                                  check_dtype=False,rtol=2.e-6,atol=2.e-9)


def window(day,freq):
    SCR.mkdir(parents=True,exist_ok=True)
    file = SCR/f"{day}_{freq}.npz"
    if "--raw" in sys.argv or not file.exists():
        _,t,y = src.load(day,freq,CHUNKS,TOTAL,offline=True)
        assert np.all(np.diff(t)>0)
        x = np.stack([y[FIRST:-1,:,prior.cut(day,k)] for k in ("prompt","near","blank")],axis=1)
        assert x.shape==(COUNT,3,2,500)
        u = t[FIRST-1:]
        if not file.exists():
            np.savez(file,t=u,x=x)
        else:
            with np.load(file) as old:
                np.testing.assert_array_equal(x,old["x"])
                np.testing.assert_array_equal(u,old["t"])
        print(day,freq,x.shape,flush=True)
    with np.load(file) as old:
        return old["t"],old["x"]


def source(day):
    raw = [window(day,f) for f in FREQS]
    np.testing.assert_array_equal(raw[0][0],raw[1][0])
    t = raw[0][0]
    prev = pd.read_csv(BASE/"layout.csv")
    row, = prev[(prev.mjd==day)&(prev["index"]==FIRST-1)].utc_s.to_list()
    np.testing.assert_allclose(t[0],row,atol=1.e-7,rtol=0.)
    return t,np.stack([x for _,x in raw],axis=2)


def frames(day,t,x):
    clash = np.diff(t)<.004001
    excluded = clash[:-1]|clash[1:]
    meta = pd.DataFrame(dict(mjd=day,index=np.arange(COUNT)+FIRST,utc=t[1:-1],
                             frame=np.arange(COUNT)//8,excluded=excluded))
    result = {}
    example = {}
    for j in range(80):
        a = np.arange(j*8,j*8+8)
        ids = a[~excluded[a]]
        if len(ids)<4:
            continue
        v = x[ids]
        key = f"g{day}_{j}"
        result[key] = rx.gram(v.astype(complex))
        if not example:
            example[key] = v
    return meta,result,example


def readout(layout,grams):
    rows = []
    for (day,j),q in layout[~layout.excluded].groupby(["mjd","frame"]):
        if len(q)<4:
            continue
        a = grams[f"g{day}_{j}"]
        assert a.shape==(3,2,len(q),len(q),2,2)
        obs = rx.out(a)
        sim = rx.simulate(a,[11747,int(day),int(j)],obs)
        t = q.utc.to_numpy()
        idx = q["index"].to_numpy()
        for i in range(len(idx)-1):
            rows.append(dict(mjd=day,frame=j,first=idx[i],second=idx[i+1],gap=t[i+1]-t[i],
                        span=t[-1]-t[0],**{k:int(v[i]) for k,v in {**obs,**sim}.items()}))
    return pd.DataFrame(rows)


def agreement(rows,window):
    pmf = np.ones(1)
    for _,q in rows.groupby("frame"):
        p = rx.agreement_distribution(q[window+"0"].to_numpy(),q[window+"1"].to_numpy())
        pmf = np.convolve(pmf,p)
    a,b = rows[window+"0"],rows[window+"1"]
    count = int((a==b).sum())
    return dict(agree=count,expected=float(pmf@np.arange(len(pmf))),
                upper=float(pmf[count:].sum()),negative1=int((a<0).sum()),negative2=int((b<0).sum()))


def summary(table):
    results,screen,controls = [],[],[]
    for day,rows in table.groupby("mjd"):
        n = len(rows)
        idx = np.random.default_rng([19794,int(day)]).integers(80,size=(1999,80))
        vec = rows.groupby("frame").size().reindex(range(80),fill_value=0).to_numpy()
        for method in METHODS:
            a = (rows["near_"+method]>0).astype(int)
            b = (rows["blank_"+method]>0).astype(int)
            g = (a-b).groupby(rows.frame).sum().reindex(range(80),fill_value=0).to_numpy()
            gains = g[idx].sum(axis=1)/vec[idx].sum(axis=1)
            lo,hi = np.quantile(gains,[.025,.975])
            results.append(dict(mjd=day,method=method,n=n,hits=int(a.sum()),blank=int(b.sum()),
                                positive=a.mean(),gain=(a-b).mean(),low=lo,high=hi,
                                passed=bool(a.mean()>=.60 and (a-b).mean()>=.08)))
            if method!="trace":
                controls.append(dict(mjd=day,method=method,n=n,**{
                    k:int((rows[k+"_"+method]>0).sum())
                    for k in ("near","random","map","band","hand","phase")}))
        a,b = [agreement(rows,k) for k in ("near","blank")]
        passed = (min(a["negative1"],a["negative2"])>=.2*n
                  and max(a["negative1"],a["negative2"])<=.8*n
                  and a["agree"]>=.65*n and a["agree"]-b["agree"]>=.1*n and a["upper"]<=.01)
        screen.append(dict(mjd=day,n=n,**a,blank=b["agree"],blank_upper=b["upper"],passed=bool(passed)))
    return pd.DataFrame(results),pd.DataFrame(screen),pd.DataFrame(controls)


def put(name,items):
    path = HERE/(name+".npz")
    if not path.exists():
        np.savez_compressed(path,**items)
    with np.load(path,allow_pickle=False) as old:
        assert set(old.files)==set(items)
        for k,v in items.items():
            np.testing.assert_allclose(v,old[k],atol=1.e-7,rtol=1.e-7)


def main():
    pin(True)
    extend(offline=True)
    parts = [frames(day,*source(day)) for day in DATES]
    layout = pd.concat([r[0] for r in parts],ignore_index=True)
    grams = {k:v for r in parts for k,v in r[1].items()}
    put("overlaps",grams)
    put("examples",{k:v for r in parts for k,v in r[2].items()})
    save("layout",layout)
    rows = readout(layout,grams)
    save("transitions",rows)
    for key,df in zip(("results","agreement","injections"),summary(rows)):
        save(key,df)
        print(df.round(5).to_string(index=False),flush=True)


if __name__=="__main__":
    main()
