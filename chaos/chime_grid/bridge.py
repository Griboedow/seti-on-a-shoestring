"""Apply the adjacent packet test in a fresh process to avoid two receiver module names."""
import sys
import numpy as np
from audit import HERE, pin, record
from reduction import data, N

sys.path.insert(0,str(HERE.parent/"gap_bridge"))
import experiment as bridge


def run(create=False):
    for stage in ("plan", "reducer", "before_angles", "additional"):
        pin(stage)
    results = {}
    for key,(name,x,off,cut) in enumerate(data(),11):
        mask = bridge.visibility(x,off)
        support = [info for _,info in bridge.support(mask,cut)]
        out = results[name] = dict(support=support, cases={})
        def evaluate(model,y):
            passed,scores = bridge.evaluate(y,mask,cut)
            out["cases"][model] = dict(trials=1 if y.ndim==2 else len(y),
                passes={k:None if v is None else int(v.sum()) for k,v in passed.items()},
                medians=[{k:float(np.median(v)) if np.isfinite(v).all() else None
                          for k,v in r.items()} for r in scores])
        evaluate("sky", np.angle(x))
        evaluate("blank", np.angle(off))
        rng = np.random.default_rng([31048,key])
        models = [*bridge.models(N,key), ("pump",bridge.pump()[None,None,:N])]
        for model,signal in models:
            a,b = rng.uniform(-np.pi,np.pi,size=(2,len(signal),2,1))
            q = np.angle(x)+signal+a+b*np.arange(N)
            evaluate(model, np.angle(np.exp(1j*q)))
        if create:
            print(name, [(r["packets"],r["lag1"],r["lag2"]) for r in support],
                  {k:c["passes"]["primary"] for k,c in out["cases"].items()})
    record("bridges",results,create)


if __name__ == "__main__":
    run("--create" in sys.argv)
