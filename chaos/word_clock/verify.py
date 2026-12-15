"""Independent algebra and replay tests for the two clocks."""
from itertools import product
import sys
import numpy as np
import pandas as pd

from fast import HERE, binning, energy, packet, plan, choice, selection, pin
from model import schedules, qscore, train, angular, chunks, rank_test
import study


def algebra():
    # Build two entire alternating words before clipping at each relative position.
    refs = []
    for r,a,b in product(range(6),range(2),range(2)):
        ticks = [2*i+(i+k)%2 for k in (a,b) for i in range(6)]
        ticks[6:] = [t+12 for t in ticks[6:]]
        refs.append(np.array(ticks[r:r+6])-2*r)
    np.testing.assert_array_equal(schedules(),refs)
    for center in [-.4,0.,.9]:
        gaps = np.diff(refs,axis=1)
        z = np.where(gaps==2,center,gaps-2)
        np.testing.assert_allclose(qscore(z).reshape(6,4).mean(axis=1),[10,8,5,4,5,8])
    rng = np.random.default_rng(8153411)
    x = np.exp(rng.normal(size=2100))
    fit = train(x)
    u = rng.normal(size=(11,5))
    # Compare upper-triangle scoring with a direct solve and determinant.
    expected = []
    for idx in refs:
        d = np.diff(np.log(np.lib.stride_tricks.sliding_window_view(x,12)[:,idx]),axis=-1)
        c = d.T@d/len(d)
        c += .01*np.diag(c).mean()*np.eye(5)
        v = (u*np.linalg.solve(c,u.T).T).sum(axis=-1)/np.square(u).sum(axis=-1)
        expected.append(np.linalg.det(c)**(-.5)*v**(-2.5))
    ref = np.log(np.array(expected).T.reshape(-1,6,4).mean(axis=-1))
    np.testing.assert_allclose(angular(u,fit),ref,atol=2.e-13)
    np.testing.assert_allclose(angular(13*u,fit),ref,atol=2.e-13)
    v,ok,n = chunks(x,fit)
    assert n==355*5 and np.all(ok)
    np.testing.assert_allclose(v.mean(axis=-1),0,atol=1.e-14)
    # Check circular shifts independently of the vectorized indicator matrix.
    _,sim,_,_ = rank_test(np.stack([x,x]),[fit,fit],[67,3])
    off = np.random.default_rng([67,3]).integers(6,size=(999,len(ok)))
    for i in [0,527,998]:
        direct = np.mean([np.roll(a,-s,axis=1) for a,s in zip(v.transpose(1,0,2),off[i])],axis=0)
        np.testing.assert_allclose(sim[:2,i],direct,atol=1.e-14)
    row = np.arange(97,dtype=float)
    y = binning((1,np.stack([row,row])),3)
    assert y[0,0]==36 and y[1,-1]==93


def summary(df,record,counts):
    assert len(df)==336 and df.min_chunks.min()>=10
    assert not record.passed.any()
    full = df[(df.pattern=="alt") & (df.contrast==1)]
    for method,expected in zip(["angular","rank"],counts,strict=True):
        t = full[full.method==method]
        assert len(t)==24 and int(t.exact.sum())==expected
        assert np.all(t.exact==(t.blind & t.right))
    ctrl = df[(df.pattern!="alt") | (df.contrast==0)]
    assert not ctrl.blind.any()


def check(raw=False,fetch=False,all_trials=False):
    plan()
    choice()
    pin("results_lock",["choice_lock.json","later.csv","later.npz","confirmation.csv",
                        "validation.csv","tess.csv"])
    algebra()
    early = packet("early",raw=raw,fetch=fetch)
    w = selection(early)
    assert w==3
    later = packet("later",raw=raw,fetch=fetch)
    test = study.save("confirmation",study.scores(later,[w]))
    assert test.eligible.all() and test.floor.max()<.68
    if all_trials:
        dev,k = study.kepler()
        val,t = study.later()
    else:
        dev,k,val,t = [pd.read_csv(HERE/(p+".csv")) for p in
                       ("development","kepler","validation","tess")]
        # Re-evaluate the independent observations and one exact simulated signal.
        models = [train(x) for x in binning(early[40],w)]
        x = {s:binning(later[v],w) for v,s in zip(later,"ABC",strict=True)}
        sky = {s:y[:,:2*(y.shape[1]//2)].reshape(2,-1,2).mean(axis=-1) for s,y in x.items()}
        study.save("tess",pd.DataFrame(study.analyze(sky,models,[2112,53])))
        r = val[val.exact].iloc[0]
        trial = 600+int(r.trial)
        streams = {s:study.previous.inject(y,"alt",1.,trial,j)[0]
                   for j,(s,y) in enumerate(x.items())}
        rep = study.analyze(streams,models,[71821,trial])
        assert all(z["passed"] and z["peak"]==r.scheduled for z in rep if z["method"]=="angular")
    summary(dev,k,[24,23])
    summary(val,t,[1,0])
    print("All 24 schedules, alignment controls, Kepler and TESS clock checks passed.")


if __name__=="__main__":
    check("--raw" in sys.argv,"--fetch" in sys.argv,"--all" in sys.argv)
