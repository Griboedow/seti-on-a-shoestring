"""Offline exact enumeration and direct nearest-template spot checks."""
import numpy as np
import pandas as pd
import bank as b


def geometry(t,data):
    p = b.templates()
    m = t["mask"].to_numpy()
    idx = np.array([b.choice(int(k)) for k in m])
    q = p[idx]
    np.testing.assert_array_equal(q>0,np.broadcast_to(b.c.BITS,q.shape))
    np.testing.assert_allclose(q[m==b.PARITY][0],b.parity.books()["parity"],atol=1.e-12)
    suffix = q[:,:,1:]
    # Every protected assignment contains the same suffixes in some order.
    expected = suffix[0][np.argsort(suffix[0,:,0])]
    for y in suffix:
        np.testing.assert_allclose(y[np.argsort(y[:,0])],expected,atol=1.e-12)
    dist = data["distances"][m]
    maximum = 2*b.c.A*np.sin(np.pi/32.)
    np.testing.assert_allclose(dist[:,0],maximum)
    assert np.isclose(t.worst,maximum).sum()==32
    assert (t.nearest==1).all()
    assert np.all(np.isclose(dist.max(axis=0),dist[m==b.PARITY]))
    assert np.sum(np.all(np.isclose(dist,dist.max(axis=0)),axis=1))==16
    a = (2*((m[:,None]>>np.arange(8))&1)-1)
    optimum = (a[:,2]!=a[:,6])&(a[:,1]!=a[:,3])&(a[:,5]!=a[:,7])
    np.testing.assert_array_equal(optimum,np.isclose(t.worst,maximum))
    np.testing.assert_array_equal(optimum&(a[:,1]!=a[:,5]),np.all(np.isclose(dist,dist.max(axis=0)),axis=1))
    short = sum(1<<j for j,s in enumerate(np.prod(2*b.c.BITS[:,:3]-1,axis=1)) if s>0)
    assert short==49980
    np.testing.assert_allclose(dist[m==short],dist[m==b.PARITY])
    means = q.mean(axis=1)
    np.testing.assert_allclose(means[:,1:],0.,atol=1.e-12)
    assert np.isclose(abs(means[:,0]).max(),abs(means[m==b.PARITY,0][0]))
    assert 51.<means[m==b.PARITY,0][0]/means[m==short,0][0]<52.


def direct(data):
    # Compare CPU and saved integer totals with the original 16-template decoder.
    for rule in (0,65535,12581,49980,b.PARITY,b.PARITY^65535):
        p = b.templates()[b.choice(rule)]
        scores = {(s,j):[] for s in b.SOURCES for j in (0,1)}
        for name,k,z,f in b.backgrounds():
            h = b.c.emit(p,f)
            obs = np.rad2deg(np.angle(z*h))/2
            ideal = np.rad2deg(np.angle(h))/2
            for j in range(5):
                w,_ = b.c.decode(obs,ideal,np.arange(1,5)!=j)
                scores[name,int(j>0)].append(w)
        for (s,j),v in scores.items():
            label = s+("_loss" if j else "_all")
            assert np.isclose(np.mean(v),data[label][rule]/data[label+"_den"],rtol=0.,atol=1.e-13)


def check():
    data,_ = b.build(b.cpu)
    a,t = b.compare(data)
    assert len(a)==256 and b.PARITY==38505
    geometry(a,data)
    direct(data)
    frb = pd.read_csv(b.HERE.parent/"word_channel"/"parity_summary.csv")
    v = pd.read_csv(b.VELA/"words.csv")
    prior = pd.concat([frb,v[v.code=="parity"]])
    for r in prior[prior.model=="local"].itertuples():
        k = r.burst+("_loss" if r.erased else "_all")
        assert np.isclose(r.word,a.loc[a["mask"]==b.PARITY,k].iloc[0],rtol=0.,atol=1.e-12)
    assert (a.floor==a.floor.max()).sum()==1 and (t.chosen==b.PARITY).all()
    assert (t.best-t.parity_loss<.006).all() and not t.passing.any()
    print("Verified 65,536 assignments, exact CPU totals, 256 protected codes and 32 maximum distances.")


if __name__=="__main__":
    check()
