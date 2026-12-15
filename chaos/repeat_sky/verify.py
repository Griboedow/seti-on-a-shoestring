"""Recheck calibrated phase tracks, lag rankings, trial accounting and the 21-slot audit."""
import sys
import numpy as np
import pandas as pd
import phases as p
import scan
import fold


def check_scores():
    rng = np.random.default_rng(515)
    for n in (118,226,1875):
        z = rng.integers(2,size=(n,2),dtype=np.int8)
        lags = scan.lag_list(n)
        ids = scan.reorder(n,33,rep=15)
        all_scores = scan.permuted(z,ids,len(lags))
        for j in (0,len(lags)//2,-1):
            lag = lags[j]
            ref = [min(np.corrcoef(u[:-lag],u[lag:])[0,1] for u in z[ix].T) for ix in ids]
            exact = np.sqrt(n-lag)*np.array(ref)
            np.testing.assert_allclose(scan.at_lag(z,ids,lag),exact,atol=2.e-12)
            np.testing.assert_allclose(all_scores[:,j],exact,atol=2.e-12)
    z = np.resize(rng.integers(2,size=21),1875)
    test = fold.check(np.stack([z,z],axis=1),fold.shifts(0))
    assert test["comb"] and test["fold"] and test["rank"]==.001
    for s,x,blank in p.record(2):
        for u in [x,blank[0]]:
            z = p.bits(u,2)
            direct = [[np.corrcoef(v[:-k],v[k:])[0,1] for v in z.T] for k in range(1,216)]
            np.testing.assert_allclose(direct,fold.curve(z),atol=2.e-12)
            a,b = z[:2*44*21].reshape(2,44,21,2).mean(axis=1)
            ref = [np.corrcoef(a[:,j],b[:,1-j])[0,1] for j in range(2)]
            np.testing.assert_allclose(fold.similarity(a,b),ref)


def check(full,raw):
    fold.locks()
    check_scores()
    seen = []
    for i,k in enumerate(p.TARGETS):
        scan.run(i,raw=raw and i==2,full=full)
        tab = pd.read_csv(p.HERE/(k+"_trials.csv"))
        assert len(tab)==len(tab.drop_duplicates(["trial","kind"]))==36
        assert set(tab.kind)=={"weak","strong","independent"} and tab.trial.nunique()==12
        assert (tab.passed==(tab.before_veto&~tab.veto)).all()
        assert (tab.exact==(tab.passed&(tab.lag==50)&(tab.kind!="independent"))).all()
        if pd.read_csv(p.HERE/(k+"_summary.csv")).passed.item():
            seen.append(k)
    assert seen==["NRT"]
    fold.run(full=full)
    df = pd.read_csv(p.HERE/"folded.csv")
    assert not (df.comb|df.fold).any()
    print("All five lag searches, four source classes, original decisions and folded profiles verified.")


if __name__=="__main__":
    check("--all" in sys.argv,"--raw" in sys.argv)
