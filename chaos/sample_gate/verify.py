"""Audit both receivers and replay Kepler data offline. Laser replays need the source cache."""
import hashlib
import json
import sys

import numpy as np
import pandas as pd

import experiment
import repetition
import gate as g


def record(create=False):
    items = sorted([*g.HERE.glob("*.csv"),g.HERE/"decisions.npz",g.HERE/"repeat_lock.json"])
    state = {}
    for p in items:
        b = p.read_bytes()
        if p.suffix!=".npz":
            b = b.replace(b"\r\n",b"\n")
        state[p.name] = hashlib.sha256(b).hexdigest()
    f = g.HERE/"results_lock.json"
    if create and not f.exists():
        f.write_bytes((json.dumps(state,indent=2,sort_keys=True)+"\n").encode())
    assert json.loads(f.read_text()) == state


def audit():
    g.lock()
    repetition.pin()
    record()
    lab = pd.read_csv(g.HERE/"lab.csv")
    mask = lab.selected & (lab.contrast==1)
    with np.load(g.HERE/"decisions.npz") as data:
        for r in lab[lab.selected & (lab.method!="known_phase")].itertuples():
            q = data[f"{r.host}_{float(r.contrast)}_{r.method}"]
            assert len(q)==892+2*1020
            assert np.isin(q,[0.,.5,1.]).all()
            np.testing.assert_allclose([v.mean() for v in np.split(q,[892,1912])],[r.cal,r.B,r.C])
    chosen = lab[mask & (lab.host=="laser")].set_index("method")
    ctl = lab[mask & lab.host.str.startswith("surrogate") & (lab.method!="zero")]
    best = ctl.sort_values("cal",ascending=False,kind="stable").drop_duplicates("host")
    assert len(best)==19
    for part in ["B","C"]:
        assert chosen[part].local>=.75 and chosen[part].local>=.1+chosen[part].gaussian
        assert chosen[part].local>=.1+best[part].median()
        assert (best[part]>=chosen[part].local).sum()==0
    q = pd.read_csv(g.HERE/"repeat.csv")
    alt = q[q.chosen & (q.pattern=="alternating")]
    for part in ["B","C"]:
        z = alt[(alt.host=="laser")].set_index("method")[part]
        assert z.local>.97 and z.local>z.gaussian>z.energy
    assert (alt[(alt.host=="laser") & (alt.method=="local")].B.iloc[0]-
            alt[(alt.host=="laser") & (alt.method=="gaussian")].B.iloc[0])<.05
    for name in ("8153411_sap","8153411_pdc"):
        for method in ("gaussian","energy"):
            row = alt[(alt.host==name)&(alt.method==method)].iloc[0]
            assert min(row.B,row.C)>.8
    for name in ("lab","sky","repeat"):
        frame = pd.read_csv(g.HERE/(name+".csv"))
        group = ["host","method","pattern" if name=="repeat" else "contrast"]
        flag = "chosen" if name=="repeat" else "selected"
        for _,t in frame.groupby(group):
            assert t[flag].sum()==1
            assert np.isclose(t.loc[t[flag],"cal"].iloc[0],t.cal.max())


def sanity():
    rng = np.random.default_rng(42)
    a = rng.lognormal(size=128)
    b = rng.integers(2,size=64)
    t = 2*np.arange(len(b))+b
    np.testing.assert_array_equal(g.gate(a,b,1.),a[t])
    np.testing.assert_array_equal(np.diff(t),2+np.diff(b))
    np.testing.assert_array_equal(g.gate(a,b,0.),g.gate(a,1-b,0.))
    x,_ = g.received(a,b,.5)
    y,_ = g.received(3*a,b,.5)
    np.testing.assert_allclose(x,y,atol=2.e-15)
    for name,schedule in repetition.SCHEDULES.items():
        starts = np.arange(0,12,2)+schedule
        opened = np.zeros((2,12),int)
        for i,k in enumerate(starts):
            opened[i,k] = 1
        assert (opened.sum(axis=1)==6).all()
        assert (np.abs(np.diff(opened,axis=1)).sum(axis=1)==(11 if name=="constant" else 6)).all()
        u,_ = repetition.sample(repetition.slices(a,True),schedule)
        if name=="constant":
            np.testing.assert_allclose(u[0,1:],u[1,:-1])
    same = np.ones((2,300,5))
    np.testing.assert_array_equal(repetition.local(same,same[0,:3]),0)
    # Removal of a native tick invalidates the five frames that contain its pair.
    a[35] = np.nan
    assert len(g.received(a,b,1.)[0])==55


if __name__=="__main__":
    audit()
    sanity()
    experiment.sky()
    repetition.run(raw="--raw" in sys.argv)
    if "--raw" in sys.argv:
        experiment.laboratory()
    print("Fixed-duty decisions, clock spacings, calibration and Kepler replays verified.")
