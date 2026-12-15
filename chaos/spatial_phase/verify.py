"""Audit the measured summaries without spreading the original workbook or MATLAB arrays."""
import itertools
import json
import sys
import numpy as np
import pandas as pd

import labels
import measure as m
import reference as r
from source import HERE, SAMPLE, build


def synthetic():
    rng = np.random.default_rng(5356)
    # Check the modulo-sector counterexample separately against equally spaced phases.
    v = r.ideal().ravel()
    np.testing.assert_allclose(np.diff(v),np.pi/500,atol=2.e-15)
    for k in (3,5,8,12,16):
        # Make every group a balanced sequence to avoid near-ties for higher harmonics.
        z = np.exp(2j*np.pi*rng.integers(k,size=1000)/k+1j*.01*rng.normal(size=1000))
        obs = m.scores(z)[0]
        assert obs["order"]==k and obs["repeat"]
    ref = np.exp(2j*np.pi*rng.integers(8,size=10000)/8)
    for start,flip in [(0,1),(2354,0),(9000,1)]:
        t = ref[start:start+1000]
        tx = t.conj() if flip else t
        z = tx*np.exp(1j*.82)+.04*(rng.normal(size=1000)+1j*rng.normal(size=1000))
        a = m.align(z,ref)
        assert a["matched"] and a["offset"]==start and a["conjugate"]==flip
    for _ in range(8):
        v = np.exp(2j*np.pi*rng.random(28))
        flags = abs(np.angle(v*np.exp(-1j*2.7)))>=np.pi/8
        axis,n,width = labels.allowed(v,flags)
        assert n and width>0
        np.testing.assert_array_equal(labels.classes(v,axis)!=0,flags)
        flags[0] = ~flags[0]
        best = r.oracle(v,flags)
        edges = np.r_[np.angle(v)+np.pi/8,np.angle(v)-np.pi/8]
        ref = np.min([np.sum((np.real(v*np.exp(-1j*(a+1.e-8)))<np.cos(np.pi/8))!=flags)
                      for a in edges])
        assert best==ref
    a,b = np.indices((8,8)).reshape(2,-1)
    target = np.array([0,*rng.permutation(np.arange(1,8))])
    solution,summary = labels.fit([(a,b,target[a]^target[b])])
    np.testing.assert_array_equal(solution,target)
    assert summary["minimum"]==0 and summary["ties"]==1


def offline():
    labels.plan()
    labels.lock()
    tables = [pd.read_csv(HERE/(s+".csv")) for s in ("measured","orders","alignment",
              "controls","errors","paired","components","consistency")]
    res,harm,align,c,e,p,parts,labs = tables
    keys = ["setup","mode","deg"]
    assert len(res)==12 and len(harm)==192 and len(c)==12*97
    assert len(e)==20 and len(labs)==len(p)==11 and len(align)==12
    for k,z in harm.groupby(keys):
        x = res.set_index(keys).loc[k]
        winners = [z.loc[z[n+"_abs"].idxmax(),"order"] for n in "ABCD"]
        assert winners==list(x[["A_order","B_order","C_order","D_order"]])
        low = z.set_index("order")[["B_real","C_real","D_real"]].min(axis=1)
        np.testing.assert_allclose([low[8],low[winners[0]]],[x.eight_min,x.retained],atol=1.e-11)
        assert x["repeat"]==(len(set(winners))==1 and x.retained>=.30)
    assert not align.matched.any() and (align.matched==(align[["B","C","D"]].min(axis=1)>=.7)).all()
    assert (c[c.kind=="cycle"].eight).all() and not c[c.kind=="rotate"]["repeat"].any()
    assert (e.errors==e[[f"block{k+1}" for k in range(10)]].sum(axis=1)).all()
    np.testing.assert_allclose(e.rate,e.errors/e.n)
    m.save("decision",m.assess(res,e))
    assert (p.bad==600-p.inside-p.extra+p.missed).all()
    assert (p.disagree==p.extra+p.missed).all() and p.strong.all()
    assert (p.oracle==0).all() and (labs.arcs==1).all()
    assert labs[labs["mode"]=="mixed"].bit_disagreement.sum()==1
    assert (labs.symbol_disagreement<=labs.bit_disagreement).all()
    assert (labs["symbol_pass"]&labs.bit_pass).all()
    assert parts.groupby("group").n.sum().to_dict()=={"B":200,"all":600}
    p8 = harm.set_index(keys+["order"]).loc[(2,"mixed",0,8)]
    proj = parts.groupby("group").original.sum()
    np.testing.assert_allclose([proj["B"],proj["all"]],[p8.B_real,np.mean([p8.B_real,p8.C_real,p8.D_real])])
    a = json.loads((HERE/"assignment.json").read_text())
    w = np.array(a["words"])
    assert sorted(w)==list(range(8)) and w[0]==0
    assert [int(j^k).bit_count() for j,k in zip(w,np.roll(w,1))]==[1]*8


def raw():
    build()
    m.run()
    r.run()
    labels.run()
    # Direct per-row checks of angles and labels, without matrix multiplication.
    a = json.loads((HERE/"assignment.json").read_text())
    words = a["words"]
    with np.load(SAMPLE) as f:
        v,b = f["symbols"],f["flags"]
    root = np.angle(np.sum(np.exp(8j*np.angle(v[0,0,0,:400]))))/8
    nominal = np.round((np.angle(v[0,0,0])-root)*4/np.pi).astype(int)%8
    p = np.exp(1j*(root+np.pi/4*nominal))
    first = last = 0
    for g,j,k in itertools.product(range(2),range(2),range(3)):
        if g+j+k==0:
            continue
        z = v[g,j,k]
        bits = b[g,j,k+2].reshape(-1,3)
        axis,n,width = labels.allowed((z/p)[:400],bits[:400].any(axis=1))
        assert n==1
        received = np.rint((np.angle(z)-root-axis)*4/np.pi).astype(int)%8
        pred = np.array([[int(q) for q in f"{words[t]^words[u]:03b}"]
                         for t,u in zip(nominal,received)])
        first += np.sum(pred[:400]!=bits[:400])
        last += np.sum(pred[400:]!=bits[400:])
    assert first==2 and last==1


if __name__=="__main__":
    synthetic()
    offline()
    if "--raw" in sys.argv:
        raw()
    print("Verified phase moments, conditional error events, label conventions and the uniform example.")
