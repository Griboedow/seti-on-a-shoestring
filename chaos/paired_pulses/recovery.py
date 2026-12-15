"""All possible starting pulses for one or two stored public fingerprints."""
import hashlib
import json

import numpy as np
import pandas as pd

from words import LABELS, ROOT, WEIGHTS, source, pin


def lock(create=False):
    pin()
    rec = {p:hashlib.sha256((ROOT/p).read_bytes().replace(b"\r\n",b"\n")).hexdigest()
           for p in ["words_lock.json","recovery.py","recovery.md","scores.csv","controls.csv","lookup.csv"]}
    path = ROOT/"recovery_lock.json"
    if create and not path.exists():
        path.write_bytes((json.dumps(rec,indent=2,sort_keys=True)+"\n").encode())
    assert json.loads(path.read_text()) == rec


def all_starts(x,median,method,n):
    p = np.lib.stride_tricks.sliding_window_view(x,8)
    if method=="median":
        v = (p[:,[0,3,6]]>median).astype(int) @ WEIGHTS
    else:
        v = p.argmax(axis=1)
    return np.lib.stride_tricks.sliding_window_view(v,n-7)[:,::8]


def decision(d,j,n):
    closest = int(d.argmin())
    best,second = np.sort(d)[:2]
    unique = best<second
    ok = best<=n//64 and second>=best+3
    return dict(candidates=len(d), best=int(best), runner=int(second),
                true_errors=int(d[j]) if j>=0 else -1, unique_true=bool(unique and j==closest),
                correct=bool(ok and j==closest), false=bool(ok and j!=closest))


def search(x,m):
    rows = []
    for k,section in enumerate(LABELS,1):
        for method in ["maximum","median"]:
            for n in (64,128):
                templates = all_starts(x[k,:,0],m[0],method,n)
                for target in ["same","other"]+(["loss"] if n==128 else []):
                    b = x[3-k if target=="other" else k,:,1]
                    data = all_starts(b,m[1],method,n)
                    for start in range(0,1300-n+1,n):
                        if target=="loss":
                            data = all_starts(np.delete(b,start+32),m[1],method,n)
                        d = np.count_nonzero(data!=templates[start],axis=1)
                        j = start if target!="other" else -1
                        rows.append(dict(section=section,method=method,pulses=n,target=target,
                                         start=start,**decision(d,j,n)))
    return pd.DataFrame(rows)


def summarize(df):
    return df.groupby(["section","method","pulses","target"],sort=False,as_index=False).agg(
        frames=("start","size"),candidates=("candidates","first"),
        unique_true=("unique_true","sum"),correct=("correct","sum"),false=("false","sum"))


def run(create=False):
    lock()
    x,_ = source()
    table = search(x,np.median(x[0],axis=0))
    summary = summarize(table)
    for name,df in [("search",table),("recovery",summary)]:
        path = ROOT/(name+".csv")
        if create and not path.exists():
            df.to_csv(path,index=False,lineterminator="\n")
        pd.testing.assert_frame_equal(df,pd.read_csv(path),check_dtype=False)
    return summary


if __name__=="__main__":
    import sys
    if "--lock" in sys.argv:
        lock(True)
    else:
        print(run(True).to_string(index=False))
