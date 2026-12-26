"""Recompute the image predictions and residuals using only committed tables."""
from pathlib import Path

import numpy as np
import pandas as pd

ROOT=Path(__file__).resolve().parent


def remove(y,a):
    x=np.column_stack((np.ones(len(a)),a[["x","y"]]))
    return y-x@np.linalg.lstsq(x,y,rcond=None)[0]


def verify():
    sources=pd.read_csv(ROOT/"archive.csv")
    checks=pd.read_csv(ROOT/"checks.csv").query("window==60").set_index("sector")
    scores=pd.read_csv(ROOT/"scores.csv").query("window==60")
    linked=pd.read_csv(ROOT/"linked.csv").query("window==60")
    frames=pd.read_csv(ROOT/"shapes.csv")
    assert set(sources.sector)==set(scores.sector)==set(frames.sector)==set(checks.index)
    assert (checks.C2<0).all() and (checks.sign_change==0).all()
    assert checks.ppm.max()<1 and checks.position_error.max()<1e-6
    for s,record in checks.iterrows():
        a=frames[frames.sector==s]
        x=a[a.inside]
        assert len(x)==record.inside and len(a)-len(x)==record.outside
        for key in ["F","D","D_even","D_odd"]:
            np.testing.assert_allclose(x[key].sum(),1,atol=1e-8)
        for key in ["P_diff","H","P_even","P_odd","H_even","H_odd"]:
            np.testing.assert_allclose(x[key].sum(),0,atol=1e-8)
        for q in scores[scores.sector==s].itertuples():
            pred=record["prior_"+q.wave]/record.prior_F
            np.testing.assert_allclose(q.factor,pred,rtol=1e-7)
            g=a[a.inside==(q.zone=="shape")]
            np.testing.assert_allclose(g[q.wave+"_pred"],pred*(g.F-g.D),atol=1e-8)
            obs=remove(g[[q.wave+"_even",q.wave+"_odd"]].values,g)
            forecast=pred*remove(g[["F"]].values-g[["D_odd","D_even"]].values,g)
            residual=np.sum((obs-forecast)**2,axis=0)
            gain=np.sum(obs**2,axis=0)-residual
            np.testing.assert_allclose([q.fold0,q.fold1],gain,atol=1e-11,rtol=1e-6)
            np.testing.assert_allclose(q.gain,gain.sum()/np.sum(obs**2),atol=1e-6)
            y=g.P_diff if q.wave=="P" else g.H
            yy=remove(y.values,g)
            pp=remove(g[q.wave+"_pred"].values,g)
            np.testing.assert_allclose(q.pooled,1-np.sum((yy-pp)**2)/np.sum(yy**2),atol=1e-6)
        for q in linked[linked.sector==s].itertuples():
            pred=record.prior_H/record.prior_P
            np.testing.assert_allclose(q.ratio,pred,rtol=1e-7)
            g=a[a.inside==(q.zone=="shape")]
            obs=remove(g[["H_even","H_odd"]].values,g)
            cross=pred*remove(g[["P_odd","P_even"]].values,g)
            gain=np.sum(obs**2,axis=0)-np.sum((obs-cross)**2,axis=0)
            np.testing.assert_allclose([q.fold0,q.fold1],gain,atol=1e-11,rtol=1e-6)
            np.testing.assert_allclose(q.gain,gain.sum()/np.sum(obs**2),atol=1e-6)
    system=pd.read_csv(ROOT/"pointing.csv").query('wave=="P" and zone=="shape"')
    assert set(checks.index)=={19,20,59,60,73}
    assert (system.gain>0).all() and (system[system.n>1].without_min>0).all()
    assert (system[system.n==1].without_min.isna()).all()
    primary=scores.query('wave=="P" and zone=="shape"').sort_values("sector")
    initial=system.query('case=="original"').sort_values("sector")
    np.testing.assert_allclose(primary.gain.values,initial.gain.values,atol=1e-8)
    assert (scores.query('wave=="P" and zone=="outer"').gain<0).sum()==4
    hold=linked.query('reserved and zone=="shape"')
    assert set(hold.sector)=={20,60,73} and (hold.gain>0).sum()==1
    print("Spatial check passed for",len(checks),"visits")


if __name__=="__main__":
    verify()
