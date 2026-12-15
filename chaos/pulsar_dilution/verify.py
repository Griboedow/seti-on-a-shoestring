"""Replay all trials and audit the new exposure, centering and harmonic moments."""
import argparse
import json
import numpy as np
from study import data, analyze, models, source, OUT
from detect import Receiver, SEG
from acquire import HERE, OLD, SIZE, URL, NAMES, manifest, previous, pin, spans


def ranges():
    a = json.loads((HERE/"ranges.json").read_bytes())
    assert a["url"]==URL and a["bytes"]==SIZE
    old = previous()
    added = []
    for (x,n,kind),p in zip(manifest(),a["pieces"],strict=True):
        assert (p["start"],p["length"])==(x,n) and len(bytes.fromhex(p["sha256"]))==32
        if (x,n) in old:
            assert p["sha256"]==old[x,n] and kind in ("header","metadata")
        else:
            added.append(n)
    with np.load(OLD/"profiles.npz") as f:
        assert not np.intersect1d(f["rotation"],NAMES).size
        occupied = np.r_[f["center"]]
    np.testing.assert_array_equal(NAMES,np.r_[80:112,144:164])
    for n,center,start,count in spans():
        assert abs(center-1500-89405.7*n/16)<=.5
        assert center-start==889 and count==1206
        assert min(abs(occupied-center))>1206
    return len(added),sum(added)


def independent(d):
    p = d["x"].astype(complex)
    b = d["off"].astype(complex)
    r = Receiver(d["intensity"],b,d["endpoints"],d["channels"])
    ref = r.fraction(p,SEG["train"])
    # The moving reference must use only mixed training products, never clean data or later pulses.
    tampered = p.copy()
    tampered[:16] *= -1j
    tampered[48:] *= 1j
    np.testing.assert_array_equal(ref,r.fraction(tampered,SEG["train"]))
    pois = p.copy()
    pois[:16] = 0
    assert r.evaluate(p,True)==r.evaluate(pois,True)
    early = r.evaluate(p,True)
    raw = r.evaluate(tampered,True)
    assert early[0]["mu"]==raw[0]["mu"] and early[0]["training"]==raw[0]["training"]
    for t in np.flatnonzero(r.longitudes):
        win = slice(max(0,t-4),min(448,t+5))
        s = SEG["train"]
        w = r.raw[s,win]
        good = w>0
        for j in (0,1):
            z = p[s,j,win][good]/r.i[s,j,win][good]
            np.testing.assert_allclose(ref[j,t],np.average(z,weights=w[good]),rtol=0,atol=2e-11)
    inj = source(r,p)
    assert np.all(abs(inj)<=np.maximum(r.i,0)+1e-10)
    q = dict(models(1))
    wave = q["message"]
    for f in (1/3,.5):
        y = p+f*inj*(wave-1)
        np.testing.assert_allclose(y-inj*(1+f*(wave-1)),p-inj,atol=2e-12)
        mu = r.fraction(y,SEG["train"])
        residual = (y-r.i*mu)*np.exp(-1j*np.angle(mu))/r.sigma
        angle = np.angle(residual.sum(axis=1))
        fit,values = r.evaluate(y,True)
        for group,s in SEG.items():
            z = angle[s]
            w = r.w[s]
            a = np.minimum(w[:,:-1],w[:,1:])
            ph = 4*z[:,:-1]-2*z[:,1:]
            if group=="train":
                origin = np.average(np.exp(1j*ph),weights=a)
                np.testing.assert_allclose(abs(origin),fit["training"],atol=1e-12)
                np.testing.assert_allclose(np.angle(origin),fit["mu"],atol=1e-12)
                continue
            row = values[group]
            direct = np.average(np.cos(ph-fit["mu"]),weights=a)
            np.testing.assert_allclose(row["forward"],direct,atol=1e-12)
            rev = np.average(np.exp(1j*(4*z[:,1:]-2*z[:,:-1])),weights=a)
            np.testing.assert_allclose(row["reverse"],abs(rev),atol=1e-12)
            lags = []
            for lag in range(1,11):
                u = np.exp(2j*(z[:,lag:]-z[:,:-lag]))
                lags.append(abs(np.average(u,weights=np.minimum(w[:,lag:],w[:,:-lag]))))
            np.testing.assert_allclose(row["short"],max(lags),atol=1e-12)
    # The noiseless law is blind to binary signs. The short veto must survive fresh labels.
    for name in ("message","alternating","cycle5","cycle6","cycle10","cycle31"):
        z = q[name][:,0]**2
        product = z[:,:-1]**2*z[:,1:].conj()
        np.testing.assert_allclose(product,product[0,0],atol=1e-12,rtol=0)
        if name.startswith("cycle"):
            lag = int(name[5:])
            np.testing.assert_allclose(z[:,lag:],z[:,:-lag],atol=1e-12,rtol=0)
    np.testing.assert_allclose(q["alternating"]**2,wave**2,atol=1e-12,rtol=0)
    # Account for the seven failures at one third without changing any gates.
    missed = []
    for j in range(24):
        _,signal = next(models(j))
        decision,parts = r.evaluate(p+(1/3)*inj*(signal-1),True)
        assert parts["A"]["passed"] and decision["ready"]
        if not decision["passed"]:
            missed.append(parts["B"])
    assert len(missed)==7 and all(x["forward"]<.12 for x in missed)
    assert sum(x["margin"]<.08 for x in missed)==5


if __name__=="__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--raw",action="store_true")
    raw = cli.parse_args().raw
    pin("results.json",OUT)
    n,m = ranges()
    d = data(raw=raw)
    independent(d)
    print(analyze(d))
    print("Verified 52 distinct Vela rotations.",n,"additional pieces,",m,
          "bytes", "rechecked" if raw else "in manifest")
