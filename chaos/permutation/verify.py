"""Recompute the code geometry, channel and summaries without the original digitization."""
from itertools import combinations
import hashlib
import json
import sys

import numpy as np
import pandas as pd

from ordering import HERE,CODES,BITS,POW,states,ordinal,pin,source,save
from reader import sky_tables,simulations,score
from channel import patterns,channel
from geometry import geometry


def slow(x,rule):
    # Independent reference, including tied decisions at either site.
    out = []
    for src in (0,1):
        tot = hit = 0
        for b in x:
            msg = sum((b[i,src]>b[7,src])*(64>>i) for i in range(7))
            template = CODES[rule][msg]
            for i,j in combinations(range(7),2):
                if (b[i,src]-b[7,src])*(b[j,src]-b[7,src])<=0:
                    continue
                tot += 1
                hit += 1+int(np.sign((b[i,1-src]-b[j,1-src])*(template[i]-template[j])))
        out.append((tot,hit))
    return np.array(out).T


def audit():
    pin()
    hashes = json.loads((HERE/"data_lock.json").read_text())
    for name,val in hashes.items():
        assert hashlib.sha256((HERE/name).read_bytes().replace(b"\r\n",b"\n")).hexdigest()==val
    rng = np.random.default_rng(4921)
    x = rng.integers(0,8,(50,8,2))
    t = states()
    # Check via the equivalent quadratic dynamics, independently of inverse ranking.
    q = -np.cos(np.pi*t/256)
    np.testing.assert_allclose(q[:,1:],1-2*q[:,:-1]**2,atol=2.e-15)
    np.testing.assert_array_equal(ordinal(q),CODES["map"])
    for name,c in CODES.items():
        assert len(np.unique(c,axis=0))==128
        np.testing.assert_array_equal(c[:,:7]>c[:,7:8],BITS)
        np.testing.assert_array_equal(np.sort(c,axis=1),np.tile(np.arange(8),(128,1)))
        np.testing.assert_array_equal(np.array(score(x[None,...],name)[1:3])[:,0,:],slow(x,name))
        both = np.stack((c,c),axis=-1)[None,...]
        np.testing.assert_array_equal(score(both,name)[0],np.ones((1,2)))
    distances,swaps = geometry()
    assert distances.query("distance==1").pairs.tolist()==[38,7]
    assert swaps.groupby("code").nearest_word.mean()["digital"]==.9375
    pattern = pd.read_csv(HERE/"patterns.csv")
    assert (pattern.groupby(["section","sorted_at"])["count"].sum()==162).all()
    results = channel(pattern)
    for _,pair in results.groupby(["section","sorted_at"]):
        v = pair.set_index("code")
        assert v.pivot_word.nunique()==1
        assert v.nearest_word["digital"]-v.nearest_word["map"]>.05
    clock,sky = [pd.read_csv(HERE/(p+".csv")) for p in ("clock","sky")]
    for tab in (clock,sky):
        np.testing.assert_allclose(tab.p_hits2/(2*tab.p_n),tab.parkes)
        np.testing.assert_allclose(tab.f_hits2/(2*tab.f_n),tab.fast)
        np.testing.assert_allclose(np.minimum(tab.fast,tab.parkes),tab.low)
    for name,df in clock.groupby("rule"):
        best = df.loc[df.low.idxmax(),"phase"]
        assert (sky[sky.rule==name].phase==best).all()
    assert not sky.passed.any() and (sky.low<.55).all()
    trials = pd.read_csv(HERE/"trials.csv")
    assert len(trials)==256 and np.array_equal(trials.exact,trials.phase==0)
    assert np.array_equal(trials.both,trials.threshold & (trials.rank_b<=.01) & (trials.rank_c<=.01))
    assert np.array_equal(trials.recovered,trials.exact & trials.both)
    assert np.array_equal(trials.recovered,trials.family==trials.rule)
    df = trials.groupby(["family","rule"],sort=False,as_index=False).agg(
        trials=("placement","size"),exact=("exact","sum"),threshold=("threshold","sum"),
        both=("both","sum"),recovered=("recovered","sum"))
    save("sensitivity",df)


if __name__=="__main__":
    audit()
    print("Verified 128 payloads, two order codes, all measured rank-pattern totals and trial decisions.")
    if "--raw" in sys.argv:
        x = source()
        channel(patterns(x))
        sky_tables(x)
        simulations(x)
        print("Replayed digitized amplitudes, within-side ordering controls and all clock searches.")
