"""Data, matched controls and a separate eligibility screen on existing stellar records."""
import sys

import numpy as np
import pandas as pd

from gate import HERE, OLD, STARS, lock, laser, save, evaluate, gate


def hosts(original):
    yield "laser",original,0.
    for seed in range(77300,77319):
        rng = np.random.default_rng(seed)
        out = [laser.randomized(x,rng) for x in original]
        yield f"surrogate_{seed}",[y for y,_ in out],max(d for _,d in out)
    rng = np.random.default_rng(77002)
    yield "shuffle",[rng.permutation(x) for x in original],np.nan
    cycle = np.random.default_rng(77003).permutation(np.sort(original[0])[8::16])
    yield "periodic",[np.tile(cycle,len(x)//256) for x in original],np.nan


def laboratory(create=False,download=False):
    lock()
    original = laser.source(download)
    rng = np.random.default_rng(61403)
    gain = [np.exp(rng.normal(0,.01,len(x))) for x in original]
    bits = [rng.integers(0,2,size=len(x)//2) for x in original[1:]]
    results,meta,diag = [],[],{}
    for name,sections,mismatch in hosts(original):
        y = [x*g for x,g in zip(sections,gain)]
        for c in [1.,.5,0.] if name=="laser" else [1.]:
            r,m,d = evaluate(y,bits,c,name,True)
            results.extend(r)
            meta.append(dict(**m,spectrum_error=mismatch))
            for method,arr in d.items():
                diag[f"{name}_{c}_{method}"] = arr
        if name=="periodic":
            block = y[0].reshape(-1,256).mean(axis=0).reshape(-1,2)
            v = []
            for a,b in zip(y[1:],bits,strict=True):
                z = gate(a,b,1.)
                errors = abs(z[:,None]-np.tile(block,(len(z)//len(block),1)))
                vote = np.sign(errors[:,0]-errors[:,1])
                v.append(float((.5+.5*vote*(2*b-1))[2:-2].mean()))
            results.append(dict(host=name,contrast=1.,method="known_phase",parameter=256,
                                selected=True,cal=v[0],B=v[1],C=v[2]))
    fp = HERE/"decisions.npz"
    if create and not fp.exists():
        np.savez_compressed(fp,**diag)
    with np.load(fp) as f:
        assert set(f.files)==set(diag)
        for k,v in diag.items():
            np.testing.assert_array_equal(v,f[k])
    save("lab_coverage",pd.DataFrame(meta),create)
    return save("lab",pd.DataFrame(results),create)


def sky(create=False):
    lock()
    sections = []
    for s in "ABC":
        with np.load(OLD/(s+".npz")) as f:
            sections.append(dict(f))
    out,info = [],[]
    for k,target in STARS.items():
        rng = np.random.default_rng(89100+int(k))
        bits = [rng.integers(2,size=n) for n in [2048,4096,4096]]
        for col in ["sap","pdc"]:
            host = f"{k}_{col}"
            a,b,c = [np.array(x[host],float) for x in sections]
            assert len(a)==len(b)==len(c)==8192
            for contrast in [1.,.5]:
                rows,m,_ = evaluate([a[:4096],a[4096:],b,c],bits,contrast,host)
                out.extend(rows)
                info.append(dict(target=target,**m))
    save("coverage",pd.DataFrame(info),create)
    return save("sky",pd.DataFrame(out),create)


def summarize(df):
    a = df[df.selected & (df.method!="zero")]
    control = a[a.host.str.startswith("surrogate")].sort_values("cal",ascending=False,kind="stable")
    control = control.drop_duplicates("host")
    print(a[~a.host.str.startswith("surrogate")].to_string(index=False))
    if len(control):
        print("Surrogates, maximum and median")
        print(control[["B","C"]].agg(["max","median"]))


if __name__=="__main__":
    summarize(laboratory(True,"--fetch" in sys.argv))
    summarize(sky(True))
