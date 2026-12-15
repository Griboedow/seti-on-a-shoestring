"""Audit disjoint pulses and recompute all discovery and simulation decisions offline."""
import numpy as np
import pandas as pd
import sys
import evaluate as e
import receiver as rx
import comparison


def tab(name):
    return pd.read_csv(e.HERE/(name+".csv"))


def compare(name,x):
    pd.testing.assert_frame_equal(x,tab(name),check_dtype=False,check_exact=False,
                                  rtol=2.e-6,atol=2.e-8)


def check_inputs():
    e.pin()
    new = tab("ranges")
    before = pd.read_csv(e.BASE/"ranges.csv")
    assert len(new)==36 and new.bytes.sum()==450000000
    assert new.sha256.str.fullmatch("[0-9a-f]{64}").all()
    for name,q in new.groupby("member"):
        earlier = before[before.member==name]
        assert len(earlier)==40 and len(q)==9
        assert np.all(np.diff(np.r_[earlier.start.to_numpy(),q.start.to_numpy()])==e.src.CHUNK)
    t = pd.concat([before,new]).sort_values("start")
    assert np.all((t.start+t.bytes).to_numpy()[:-1]<=t.start.to_numpy()[1:])
    obs = tab("layout")
    assert len(obs)==1280 and obs.mjd.nunique()==2
    for day,rows in obs.groupby("mjd"):
        assert day in e.DATES and rows["index"].tolist()==list(range(2560,3200))
        assert np.array_equal(rows.frame,(rows["index"]-2560)//8)
        d = np.diff(rows.utc)
        assert np.all(d>0)
        np.testing.assert_array_equal(rows.excluded.to_numpy()[1:-1],
                                      (d[:-1]<.004001)|(d[1:]<.004001))
    return obs


def audit(obs):
    with np.load(e.HERE/"overlaps.npz") as file:
        grams = {k:file[k] for k in file.files}
    for v in grams.values():
        np.testing.assert_allclose(v,v.transpose(0,1,3,2,5,4).conj(),rtol=1.e-7,atol=1.e-7)
    with np.load(e.HERE/"examples.npz") as f:
        assert len(f.files)==2
        for key in f.files:
            w = f[key].astype(complex)
            v = grams[key]
            for i,j in zip(range(1,len(w)),range(len(w)-1)):
                for k in range(3):
                    np.testing.assert_allclose(w[i,k]@w[j,k].conj().transpose(0,2,1),
                                               v[k,:,i,j],rtol=1.e-7,atol=1.e-7)
            # Directly reverse tail samples and prove measured intensity is unchanged.
            signed = w.copy()
            signed[::2,1] *= -1
            np.testing.assert_array_equal(abs(w)**2,abs(signed)**2)
            a,b = rx.out(v),rx.out(rx.gram(signed))
            for method in e.METHODS:
                np.testing.assert_array_equal(a["near_"+method],-b["near_"+method])
    rows = e.readout(obs,grams)
    compare("transitions",rows)
    assert not rows.duplicated(["mjd","first"]).any()
    assert not rows.duplicated(["mjd","second"]).any()
    assert (rows.gap>=.004001).all() and (rows["first"]<rows["second"]).all()
    for name,d in zip(("results","agreement","injections"),e.summary(rows)):
        compare(name,d)
    assert obs.excluded.sum()==26 and len(rows)==1094 and len(grams)==160
    assert (rows.near_simple>0).sum()==624 and (rows.near_joint>0).sum()==562
    assert not tab("results").passed.any() and not tab("agreement").passed.any()
    assert tab("agreement").agree.sum()==544
    return rows


def pilots(rows):
    a,b = tab("pilot_events"),tab("matched")
    assert len(a)==314 and (a.near>0).sum()==251
    assert len(b)==274 and b[["pilot","simple","joint"]].sum().tolist()==[176,154,129]
    assert (a.n_train>=16).all() and (a.age>0).all()
    v = rows[rows.frame%4==3]
    assert list(zip(v.mjd,v["first"],v["second"]))==list(zip(b.mjd,b["first"],b["second"]))
    for label in ("simple","joint"):
        np.testing.assert_array_equal(b[label],v["near_"+label]>0)
        np.testing.assert_array_equal(b[label+"_blank"],v["blank_"+label]>0)
    y = a.set_index(["mjd","index"])
    for q in b.itertuples():
        first,second = y.loc[(q.mjd,q.first)],y.loc[(q.mjd,q.second)]
        assert (first.near*second.near>0)==q.pilot
        assert (first.blank*second.blank>0)==q.pilot_blank


if __name__=="__main__":
    pilots(audit(check_inputs()))
    if "--raw" in sys.argv:
        e.main()
        comparison.run()
    print("New differential frames, both Gram matrices, joint sign choices and paired controls verified.")
