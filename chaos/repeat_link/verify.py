"""Check noncircular lag comparisons separately from the FFT score."""
import sys
import numpy as np
import pandas as pd
from lag import HERE, OLD, PANELS, lock, lag_list, values, run, trials, reorder


def direct(bits):
    out = []
    for p in lag_list(len(bits)):
        x,y = bits[p:],bits[:-p]
        out.append(np.sqrt(len(x))*np.corrcoef(x,y)[0,1] if np.ptp(x) and np.ptp(y) else 0.)
    return np.array(out)


def check(full):
    lock()
    real,summary = run(full=full)
    with np.load(OLD/"decisions.npz") as f:
        for i,k in enumerate(PANELS):
            z = f[k]
            np.testing.assert_allclose(values(z.T),np.stack([direct(v) for v in z.T]),atol=2.e-12)
            sh = reorder(len(z),87510+i)
            np.testing.assert_array_equal(np.sort(sh,axis=-1),np.broadcast_to(np.arange(len(z)),sh.shape))
        assert not values(np.zeros(191)).any()
    scores = real.set_index(["panel","channel"])
    assert scores.at[("fig2b","transmitter"),"exact"]
    assert not scores.at[("fig3b","transmitter"),"detected"]
    for k in ["fig2b","fig3b"]:
        assert all(scores.at[(k,v),"exact"] for v in ["original","difference"])
    assert summary.useful.sum()==3
    a = pd.read_csv(HERE/"sensitivity.csv")
    assert len(a)==384 and len(a.drop_duplicates(["panel","kind","trial","channel"]))==384
    assert (a.detected==(a["rank"]<=.01)).all()
    assert (a.exact==(a.detected&(a.period==a.lag))).all()
    print("Noncircular lag scores, all published traces and repeated command checks verified.")


if __name__=="__main__":
    check("--all" in sys.argv)
