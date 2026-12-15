"""Audit causal forecasts, support, branch handling and complete receiver counts."""
import json
import sys
import hashlib
import numpy as np
from tracker import TAU,forecast,previous,changes,support
from study import HERE,run,visits,exposure


def direct(w,d,t):
    bins=np.arange(max(0,t-41),t-1)
    weights=np.minimum(w[bins],w[bins+1])
    def fit(ix):
        wt=weights[ix]
        if not wt.any():
            return 0.,0.,0.
        ref=np.angle(np.dot(wt,d[bins[ix]]))
        return ref,np.average(bins[ix],weights=wt),wt.sum()**2/np.dot(wt,wt)
    c,_,n=fit(slice(None))
    a,j,m=fit(bins<t-21)
    b,k,l=fit(bins>=t-21)
    if n>=12 and min(m,l)>=4:
        rate=np.angle(np.exp(1j*(b-a)))/(k-j)
        return c,b+rate*(t-k),rate,n
    return c,c,0.,n


def synthetic():
    n=256
    rng=np.random.default_rng(550)
    y=rng.uniform(-np.pi,np.pi,size=(2,n))
    w=rng.uniform(.25,1,size=n)
    w[85:130]=0
    z=np.exp(2j*y)
    d=z[:,:-1]**2*z[:,1:].conj()
    pred=forecast(d,w,140)
    check=previous(w)
    for t in range(2,n):
        c,a,b,count=direct(w,d[0],t)
        assert bool(check["good"][t])==(count>=12)
        if count>=12:
            np.testing.assert_allclose(np.exp(1j*np.array([c,a,b])),
                np.exp(1j*np.array([pred["constant"][0][0,t],pred["affine"][0][0,t],
                                    pred["affine"][1][0,t]])),atol=2e-10)
    # Altering all samples at and after a target cannot affect its local prediction.
    for t in (64,165,175,241):
        changed=z.copy()
        changed[:,t:]=np.exp(1j*rng.uniform(-np.pi,np.pi,(2,n-t)))
        q=forecast(changed[:,:-1]**2*changed[:,1:].conj(),w,140)
        for key in ("constant","affine"):
            np.testing.assert_array_equal(q[key][0][...,:t+1],pred[key][0][...,:t+1])
    for m in (2,4,8):
        slope=.077
        x=np.arange(n)*slope+.9
        k=rng.integers(m,size=n)
        u=np.resize(np.array([1.,2.,4.,8.,7.,5.])/9,n)
        y=np.angle(np.exp(1j*(x+TAU*(u+k))/m))
        z=np.exp(1j*m*y)
        d=z[:-1]**2*z[1:].conj()
        a,b=forecast(d,np.ones(n),120)["affine"]
        np.testing.assert_allclose(b[42:],slope,atol=2e-11)
        np.testing.assert_allclose(np.exp(1j*(a+b-x)[42:]),1,atol=2e-11)
        np.testing.assert_array_equal(changes(y,m,a+b)[42:],(np.diff(k)%m)[42:])


def measurements():
    saved=json.loads((HERE/"trials.json").read_bytes())
    for name,x,off,cut in visits():
        w=exposure.weights(x,off)[0]
        used=np.zeros(len(w),bool)
        for i in range(len(w)):
            v=w[max(0,i-41):i]
            pairs=np.minimum(v[:-1],v[1:])
            used[i]=pairs.any() and pairs.sum()**2>=12*(pairs@pairs)-1e-10
        for j,(ix,wt,meta) in enumerate(support(w,cut)):
            region=range(ix.start,ix.stop)
            counts=[sum(all(w[t:t+d]>0) and used[t] and (not extra or used[t+1])
                        for t in region if t+d<=ix.stop) for d,extra in
                    ((1,False),(2,False),(3,False),(2,True))]
            assert counts==meta["counts"]==saved[name]["coverage"][j]["counts"]
        for order in saved[name]["orders"].values():
            assert not any(order["candidate"].values())
            for key,summary in order["simulated"]["full"].items():
                for metric in ("one_0","one_1","two_0","two_1"):
                    np.testing.assert_allclose(summary[metric],order["sky"][key][metric],atol=1e-8)


if __name__=="__main__":
    for key in ("result_lock","figures"):
        for path,digest in json.loads((HERE/(key+".json")).read_bytes()).items():
            b=(HERE/path).read_bytes()
            if not path.endswith(".png"):
                b=b.replace(b"\r\n",b"\n")
            assert hashlib.sha256(b).hexdigest()==digest,path
    synthetic()
    measurements()
    run()
    print("Verified local forecasts, phase lifts, support and all six time series.")
