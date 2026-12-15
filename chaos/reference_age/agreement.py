"""Exact per-section hypergeometric null for cross-band sign agreement."""
from math import comb
import numpy as np
import pandas as pd
from cache import HERE
from replay import pin, save


def distribution(n,m,k):
    p = np.zeros(n+1)
    for j in range(max(0,m+k-n),min(m,k)+1):
        p[n-m-k+2*j] += comb(m,j)*comb(n-m,k-j)/comb(n,k)
    np.testing.assert_allclose(p.sum(),1.,atol=1.e-12)
    return p


def check(events,z):
    results = []
    for day,dates in events.groupby("mjd"):
        for j,key in enumerate(("near","blank")):
            signs = z[dates.index,j,:].real>=0
            observed = int((signs[:,0]==signs[:,1]).sum())
            expected,pmf = 0.,np.ones(1)
            for ii in dates.groupby(["group","section"]).indices.values():
                n = len(ii)
                m,k = map(int,signs[ii].sum(axis=0))
                pmf = np.convolve(pmf,distribution(n,m,k))
                expected += (m*k+(n-m)*(n-k))/n
            np.testing.assert_allclose(np.arange(len(pmf))@pmf,expected)
            results.append(dict(mjd=day,window=key,n=len(dates),observed=observed,
                                expected=expected,excess=(observed-expected)/len(dates),
                                upper=pmf[observed:].sum()))
    return pd.DataFrame(results)


def run():
    pin()
    with np.load(HERE/"projections.npz") as f:
        out = check(pd.read_csv(HERE/"events.csv"),f["axis"])
    save("agreement",out)
    print(out.round(5).to_string(index=False))


if __name__=="__main__":
    run()
