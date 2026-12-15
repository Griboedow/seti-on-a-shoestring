"""Freeze both alternative receivers on one voltage interval in sequence file 0001."""
import json
import sys
import numpy as np
import pandas as pd
from angle import fit, series, evaluate
from intake import HERE, LOCK, PLAN, FIELD, pin, load, advance, get, save


def train():
    data = load("A","W3")
    result = [fit(v) for v in series(data)]
    path = HERE/"forecast.json"
    if not path.exists():
        path.write_bytes((json.dumps(result,indent=2)+"\n").encode())
    pin("lock.json",LOCK,True)
    check = json.loads(path.read_text())
    for i,m in enumerate(result):
        for k,v in m.items():
            np.testing.assert_allclose(v,check[i][k],rtol=1.e-6,atol=1.e-10)
    return check


def run():
    pin("plan.json",PLAN)
    pin("lock.json",LOCK)
    models = train()
    results,draws,geometry = [],[],[]
    for s in "ABC":
        data,off = [load(s,f) for f in FIELD]
        n = advance(s)
        assert n%8==0
        out,null = evaluate(series(data),data,off,models,n//8,None if s=="A" else [1609,ord(s)])
        results.extend(dict(stage=s,**r) for r in out)
        draws.extend(dict(stage=s,**r) for r in null)
        for f,d in zip(FIELD,(data,off)):
            u,v = d["means"]
            geometry.append(dict(stage=s,field=f,norm1=np.linalg.norm(u),norm2=np.linalg.norm(v),
                                 base=u@v,sine=u[2]*v[1]-u[1]*v[2]))
    return pd.DataFrame(results),pd.DataFrame(draws),pd.DataFrame(geometry)


if __name__=="__main__":
    if "fit" in sys.argv:
        get("A","W3")
        print(train(),flush=True)
    if "check" in sys.argv:
        for s in "ABC":
            for f in FIELD:
                if (s,f)!=("A","W3"):
                    get(s,f)
        r,n,g = run()
        for k,v in zip(("measurements","nulls","geometry"),(r,n,g)):
            save(k,v)
        print(r.round(5).to_string(index=False),flush=True)
        print(g.round(5).to_string(index=False))
