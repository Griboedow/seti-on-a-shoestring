"""One additional inverse branch stores parity in the fourth angle."""
import sys
import hashlib
import json
from unittest.mock import patch
import numpy as np
import pandas as pd
import channel as c

FILES = ["parity.md","parity.py","plan.json","blocks.csv","summary.csv"]


def pin(create=False):
    c.pin()
    d = {k:hashlib.sha256((c.HERE/k).read_bytes().replace(b"\r\n",b"\n")).hexdigest()
         for k in FILES}
    f = c.HERE/"parity_lock.json"
    if create and not f.exists():
        f.write_bytes((json.dumps(d,indent=2)+"\n").encode())
    assert d==json.loads(f.read_text())


def seeds():
    s = 2*c.BITS-1
    v = np.column_stack((s,s.prod(axis=1)))
    return {"map":c.inverse(s),"parity":c.inverse(v)}


def books():
    return {"parity":c.A*c.trajectory(seeds()["parity"],4)}


def initialization():
    rows = []
    for code,u in seeds().items():
        template = c.A*c.trajectory(u,4)
        for denominator in (128,64,32):
            for direction in (-1,1):
                y = 1.-np.abs(1.-((u+direction/denominator)%2))
                observed = c.A*c.trajectory(y,4)
                for slot in range(5):
                    w,b = c.decode(observed,template,np.arange(1,5)!=slot)
                    rows.append(dict(code=code,offset=direction/denominator,missing=slot,word=w,bit=b))
    return pd.DataFrame(rows)


def run():
    pin()
    with patch.object(c,"books",books):
        ideal = c.ideal()
        t = c.run()
    original = pd.read_csv(c.HERE/"blocks.csv")
    pairs = []
    for key in ("map","oscillator","cyclic"):
        together = pd.concat([t.assign(code="map"),original[original.code==key].assign(code="oscillator")])
        _,diff = c.report(together)
        pairs.append(diff.assign(reference=key))
    # Keep one entry per measured condition and encoder.
    q = t.assign(erased=t.missing>0).groupby(["burst","model","erased"],as_index=False).agg(
        blocks=("block","nunique"),word=("word","mean"),bit=("bit","mean"))
    return ideal,t,q,pd.concat(pairs,ignore_index=True),initialization()


if __name__=="__main__":
    if "--lock" in sys.argv:
        pin(True)
        raise SystemExit
    results = run()
    for name,q in zip(("ideal","blocks","summary","comparison","precision"),results):
        c.write("parity_"+name,q)
    a,t,q,d,p = results
    print(a.round(5).to_string(index=False))
    print(q[q.model=="local"].round(5).to_string(index=False))
    print(d[d.model=="local"].round(5).to_string(index=False))
    print(p.assign(erased=p.missing>0,error=abs(p.offset)).groupby(["code","error","erased"]).word.mean())
