"""Audit grouping by frame, the earlier one-event analysis and all synthetic trials."""
import numpy as np
import pandas as pd
import replay as r


def check():
    t,a = r.run()
    b,c = r.summary(t)
    for name,q in (("trials",t),("angles",a),("controls",b),("sensitivity",c)):
        pd.testing.assert_frame_equal(q,pd.read_csv(r.HERE/(name+".csv")),check_dtype=False,
                                      check_exact=False,rtol=1.e-8,atol=1.e-10)
    prior = pd.read_csv(r.SRC/"trials.csv")
    base = t[(t.sd==-1)&(t["repeat"]==1)&(t.generator!="sky")]
    for row in base.itertuples():
        v = prior[(prior.mjd==row.mjd)&(prior.case=="measured")&
                  (prior.seed==row.seed)&(prior.generator==row.generator)]
        assert len(v)==4
        assert v.passed.all()==row.both
        assert v[v.horizon==1].hits.sum()==row.hits1
        assert v[v.horizon==2].hits.sum()==row.hits2
    for day,frame,rank,data in r.sample():
        for m in r.RATES:
            g,idx,z = r.groups(frame,rank,data,m)
            out = []
            for j in np.unique(frame):
                x = data[frame==j]
                for k in range(len(x)//m):
                    out.append(x[m*k:m*(k+1)].sum(axis=0))
                    assert g[len(out)-1]==j and idx[len(out)-1]==k
            np.testing.assert_array_equal(z,out)
            # Apply rotations before grouping, then check equality with rotating the sum.
            phase = np.exp(1j*np.linspace(-1.,1.,len(g)))
            raw = data.copy()
            for u,(j,k) in enumerate(zip(g,idx)):
                raw[(frame==j)&(rank//m==k),0] *= phase[u]
            _,_,test = r.groups(frame,rank,raw,m)
            np.testing.assert_allclose(test[:,0],z[:,0]*phase[:,None],rtol=1.e-10,atol=1.e-8)
            np.testing.assert_array_equal(test[:,1],z[:,1])
    assert len(t)==2*(len(r.RATES)*(4*32+2)+len(r.SIGMAS)*5*32)
    assert c[c.usable].sd.tolist()==[0,5,10,15,20]
    assert not t[t.generator=="sky"].both.any()
    print(f"Verified {len(t)} date-level passages, grouped rotations and one-pulse identity.")


if __name__=="__main__":
    check()
