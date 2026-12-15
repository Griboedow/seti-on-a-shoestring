"""Audit the coverage change, simulate arbitrary phase and replay the recorded sky."""
import sys
import hashlib
import json

import numpy as np
from window import HERE, MV, WIN, analyze, boundaries, load, sensitivity, sky, contrast


def initial():
    before = json.loads((HERE/"plan_initial.json").read_text())
    for name,value in before.items():
        path = HERE/("window_initial.py" if name=="window.py" else name)
        assert hashlib.sha256(path.read_bytes().replace(b"\r\n",b"\n")).hexdigest()==value


def audit(x):
    first_counts = []
    for s in "ABC":
        t,y = x[MV,s]
        y = y[:,(-t)%12:]
        n = len(y[0])//2
        pair = y[:,:n*2:2]+y[:,1:n*2:2]
        first_counts.append(len(contrast(pair)[1]))
        assert len(contrast(pair,10)[1])>=30
    assert first_counts==[0,14,46]
    record = sky(x)
    assert record.chunks.min()>=30 and not record.passed.any()
    mv = record[(record.kic==MV)&(record.flux=="sap")]
    assert mv.peak.tolist()==[4,1,0] and mv.groups.tolist()==[2322,3640,4885]
    assert np.allclose(mv["rank"],[.224,.851,.845])
    assert (record[record.kic!=MV].ptarget>.01).all()
    z = sensitivity(x)
    assert (z.min_chunks>=30).all()
    alt = z[(z.pattern=="alt")&(z.contrast==1)]
    assert len(alt)==24 and alt.acquired.sum()==2 and alt.transfer.sum()==10
    assert alt.exact.sum()==2 and z.blind.sum()==2
    assert (alt[[s+"_sap" for s in "ABC"]].mean()>.79).all()


def analytic():
    # A perfectly resolved linear trend sampled at alternating spacings.
    rng = np.random.default_rng(35810)
    r = np.exp([0.,3.,4.,7.,8.,11.])
    np.testing.assert_allclose(boundaries(r),.64)
    np.testing.assert_allclose(boundaries(6*r[::-1]),.64)
    np.testing.assert_allclose(boundaries(np.ones(6)),0.)
    q = rng.normal(size=(42,360))
    y = np.exp(np.stack([q,q]).reshape(2,-1))
    v,n = contrast(y)
    assert np.all(n==59)
    u = boundaries(WIN(y[0,:360],6)[:354]).reshape(59,6)
    np.testing.assert_allclose(v[0,0],u.mean(axis=0)-u.mean(),atol=1.e-14)
    # Every rolled control ties on a flat input.
    assert not any(row["passed"] for row in analyze({s:np.ones_like(y) for s in "ABC"},[1]))


if __name__=="__main__":
    initial()
    analytic()
    audit(load(raw="--raw" in sys.argv,fetch="--fetch" in sys.argv))
    print("Both coverage rules, 168 sensitivity trials and all 18 clock evaluations verified.")
