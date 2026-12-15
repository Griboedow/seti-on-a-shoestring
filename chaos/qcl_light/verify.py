"""Recheck synchronization, cell-local fitting, display uncertainty and thresholds."""
import sys
import numpy as np
from reader import run,reference,center,nuisance,decode
from reconstruct import run as reconstruct
from traces import packet


def tests():
    rng = np.random.default_rng(8644)
    a = rng.normal(size=(22,200))
    # A true reversed, delayed reference with a different DC level per cell.
    y = -2*np.roll(a,6,axis=1)+rng.normal(size=(22,1))
    x = center(a[:,30:170])
    bank = reference(y)
    i,g,r = nuisance(x,bank,8)
    np.testing.assert_allclose([i,g,r],[36,-.5,-1],atol=2.e-14)
    bank[:,8:] = 0
    np.testing.assert_allclose(nuisance(x,bank,8),[i,g,r])
    labels = rng.integers(2,size=22).astype(bool)
    metrics,_,_ = decode(np.zeros((22,140)),labels,8)
    assert metrics["auc"]==metrics["balanced"]==.5
    lo = decode(x,labels,8)[2]
    labels[8:] = ~labels[8:]
    np.testing.assert_allclose(decode(x,labels,8)[2],lo)


def main():
    tests()
    data = run(raw="--raw" in sys.argv,fetch="--fetch" in sys.argv)
    r = data["reference"]
    assert (r.better_power==0).all() and (r.reference_pass==(r.panel!="d")).all()
    assert not r.bits_pass.any()
    np.testing.assert_allclose(r[r.reduction=="mean"].test_r,[.65854,-.93340,.92638],atol=.00001)
    d = data["decisions"].query('panel=="d" and reduction=="mean"')
    assert (d.paired==d.published).sum()==13
    for name,n in {"source":14,"receiver":14,"paired":10,"published":12}.items():
        assert ((d[name]>0)==d.truth).sum()==n
    f,s,p = reconstruct()
    assert (f.difference_full>.95).all()
    assert (f.difference_full-f.variance_full>.1).all()
    assert (abs(f.ratio+1)<.05).all() and (f.free_full>.999).all()
    assert (s.query('method=="difference" and part=="test"').errors==0).all()
    assert (p.loc[(p.published>0)!=p.truth,"index"]==8).all()
    assert len(p.loc[(p.published>0)!=p.truth])==4
    sample = packet()["d_published"]
    assert sample.shape==(4,25,200)
    print("Three analog panels, four display reductions, all 1,120 shifted controls and fits verified.")


if __name__=="__main__":
    main()
