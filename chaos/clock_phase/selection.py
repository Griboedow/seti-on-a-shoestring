"""Audit width preferences after both discovery fits, without changing either one."""
from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache
import numpy as np
import pandas as pd
from resolve import resolve, pin, save
from observations import load, SCANS, LOCK


@lru_cache(maxsize=2)
def source(scan):
    return load(scan,"fit")


def one(job):
    scan,k = job
    x = source(scan)
    b = dict(x)
    b["1667"] = np.roll(x["1667"],k,axis=-1)
    fit = resolve(b)
    m = fit["chosen"]
    return dict(scan=scan,shift=int(k),width=m["w"],initial=fit["initial"]["score"],
                origin=m["origin"],edge=m["score"],rho=max(fit["rho_initial"],fit["rho_alternative"]))


def jobs():
    return [(s,k) for s in SCANS for k in np.random.default_rng(
        [3708,ord(s)]).choice(np.arange(129,8192-128),size=399,replace=False)]


def run():
    pin("lock.json",LOCK)
    with ProcessPoolExecutor(max_workers=4) as pool:
        df = pd.DataFrame(pool.map(one,jobs(),chunksize=8))
    save("reacquired",df)
    print(pd.crosstab(df.scan,df.width))
    for s in SCANS:
        reference = one((s,0))
        v = df[df.scan==s]
        print(s,reference,(v.initial>=reference["initial"]).sum(),(v.rho>=reference["rho"]).sum())


if __name__=="__main__":
    run()
