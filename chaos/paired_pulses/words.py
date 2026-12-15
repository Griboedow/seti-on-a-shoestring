"""Word agreement on fixed pulse blocks, without access to the other site's cut."""
import hashlib
import json

import numpy as np
import pandas as pd

from extract import ROOT, STEP, TABLE
from verify_extract import verify

LABELS = ["B","C"]
WEIGHTS = np.array([4,2,1])
H = np.array([[int(a^b).bit_count() for b in range(8)] for a in range(8)])


def pin(create=False):
    rec = {p:hashlib.sha256((ROOT/p).read_bytes().replace(b"\r\n",b"\n")).hexdigest()
           for p in ["protocol.md","words.py","extract.py","verify_extract.py","audit.json"]}
    path = ROOT/"words_lock.json"
    if create and not path.exists():
        path.write_bytes((json.dumps(rec,indent=2,sort_keys=True)+"\n").encode())
    assert json.loads(path.read_text()) == rec


def source():
    verify(require_cache=True)
    data = pd.read_csv(TABLE)
    x = data[["parkes","fast"]].to_numpy().reshape(3,1300,2)
    # Work in integer drawing units so that ties and one-step gaps are exact.
    x = np.rint(x/STEP[::-1]).astype(int)
    return x,data["paper_reject"].to_numpy(bool).reshape(3,1300)


def words(x,median):
    z = x[:1296].reshape(-1,8,2)
    maximum = z.argmax(axis=1)
    bits = z[:,[0,3,6]]>median
    binary = np.einsum("ijk,j->ik",bits.astype(int),WEIGHTS)
    gap = np.diff(np.sort(z,axis=1)[:,-2:],axis=1)[:,0]
    return {"maximum":maximum,"median":binary},gap


def shifted(x,y):
    # shift zero belongs to the reference rank.
    return np.array([int((x==np.roll(y,d)).sum()) for d in range(len(x))])


def confusion(x,y):
    return np.bincount(8*x+y,minlength=64).reshape(8,8)


def measures(c):
    return dict(n=int(c.sum()),same=int(np.trace(c)),bit_errors=int((H*c).sum()),
                parkes_min=int(c.sum(axis=1).min()),fast_min=int(c.sum(axis=0).min()))


def assess(c,shifts):
    s = measures(c)
    assert s["same"]==shifts[0]
    s["as_good"] = int((shifts[1:]>=s["same"]).sum())
    s["rank"] = (1+s["as_good"])/len(shifts)
    s["passes"] = (s["same"]>=.95*s["n"] and s["rank"]<=.01 and
                   min(s["parkes_min"],s["fast_min"])>=8)
    return s


def frames(dist,negative):
    order = np.argsort(dist,axis=1)
    a = order[:,0]
    best,second = np.sort(dist,axis=1)[:,:2].T
    accept = (best<=1) & (second-best>=3)
    correct = (a==np.arange(len(a))) & (not negative)
    k = int((accept & correct).sum())
    err = int((accept & ~correct).sum())
    return dict(accepted=int(accept.sum()),correct=k,wrong=err,abstain=int((~accept).sum()),
                passed=err==0 and (negative or k>=18))


def analyze():
    x,reject = source()
    median = np.median(x[0],axis=0)
    summary,allrows,lookups,bench,agg = [],[],[],[],{}
    for block,section in enumerate(LABELS,1):
        a,b = x[block],x[3-block]
        clean = ~reject[block,:1296].reshape(-1,8).any(axis=1)
        single = (a>median).astype(int)
        bench.append(dict(section=section,pulses=len(a),disagree=int(np.diff(single,axis=1).astype(bool).sum()),
                          joint_reject=int(reject[block].sum())))
        groups,gap = words(a,median)
        b_groups,_ = words(b,median)
        for method,group in groups.items():
            key = section+"_"+method+"_"
            info = dict(section=section,method=method)
            u,v = group.T
            mat = confusion(u,v)
            shifts = shifted(u,v)
            agg[key+"shifts"] = shifts
            agg[key+"table"] = mat
            r = assess(mat,shifts)
            if method == "maximum":
                near = (gap<=1)
                ties = gap==0
                r.update(parkes_near=int(near[:,0].sum()),fast_near=int(near[:,1].sum()),
                         any_near=int(near.any(axis=1).sum()),any_tie=int(ties.any(axis=1).sum()),
                         guaranteed=int(((u==v) & ~near.any(axis=1)).sum()))
            summary.append(info|r)
            # Absolute sign agreement for every possible payload.
            for payload in range(8):
                assert np.array_equal(((payload+u)%8-v)%8==payload,u==v)
            for control in ["clean","earlier","later","missing"]:
                if control=="clean":
                    c = confusion(u[clean],v[clean])
                else:
                    if control=="missing":
                        if method!="maximum":
                            continue
                        q = a.copy()
                        q[3::8,1] = np.iinfo(q.dtype).min
                    else:
                        q = np.roll(a,1 if control=="earlier" else -1,axis=0)
                    c = confusion(u,words(q,median)[0][method][:,1])
                agg[key+control] = c
                allrows.append(info|dict(control=control)|measures(c))
            for negative,remote in [(False,v),(True,b_groups[method][:,1])]:
                left = u[:160].reshape(20,8)
                right = remote[:160].reshape(20,8)
                d = np.count_nonzero(left[:,None,:]!=right[None,:,:],axis=2)
                agg[key+("other" if negative else "same")] = d
                lookups.append(info|dict(other_section=negative)|frames(d,negative))
    return {"scores":pd.DataFrame(summary),"controls":pd.DataFrame(allrows),
            "lookup":pd.DataFrame(lookups),"single":pd.DataFrame(bench)},agg


def reproduce(create=False):
    pin()
    tables,stats = analyze()
    p = ROOT/"counts.npz"
    if create and not p.exists():
        np.savez_compressed(p,**stats)
    with np.load(p) as cached:
        assert set(cached.files)==set(stats)
        for key,val in stats.items():
            np.testing.assert_array_equal(cached[key],val)
    for name,df in tables.items():
        p = ROOT/(name+".csv")
        if create and not p.exists():
            df.to_csv(p,index=False,float_format="%.14g",lineterminator="\n")
        pd.testing.assert_frame_equal(df,pd.read_csv(p),check_dtype=False,
                                      check_exact=False,rtol=1.e-9,atol=1.e-9)
    return tables


if __name__=="__main__":
    import sys
    if "--lock" in sys.argv:
        pin(create=True)
    else:
        for name,df in reproduce(create=True).items():
            print(name,df.to_string(index=False),sep="\n")
