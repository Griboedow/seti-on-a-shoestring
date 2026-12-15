"""Reproduce the two tests and independently inspect timing, causality and measurement."""
import argparse
import json
import numpy as np
from study import TEST, OUTPUT, compare
from reduce import N, NT, PULSES, build, data, weights, rule
from receiver import Match, box, tracker, SEG
from archive import HERE, TABLE, META, STRIP, FILES, ROOT, SHIFT, PERIOD, Reader, pin
from collect import spans
import pilot
import reference


def receipts():
    saved = {}
    for stem in ("cal","timing","reference","observation"):
        rows = json.loads((HERE/(stem+"_ranges.json")).read_bytes())
        key = "cal" if stem in ("cal","reference") else "obs"
        name,length,block,nrows,_,_ = FILES[key]
        assert rows["file"]==name and rows["bytes"]==length and rows["url"]==ROOT+name
        expected = [(0,TABLE)]
        seen = set()
        windows = {"cal":[(0,8192)],"reference":[(819200,8192)],"timing":[(0,18000)],
                   "observation":[(s,n) for _,_,_,s,n in spans()]}[stem]
        for start,count in windows:
            stop = start+count
            for j in range(start//block,(stop-1)//block+1):
                assert 0<=j<nrows
                a = TABLE+j*(META+STRIP*block)
                if j not in seen:
                    expected.append((a,META))
                    seen.add(j)
                low,high = max(j*block,start),min(stop,(j+1)*block)
                base = a+META+(low-j*block)*STRIP
                m = (high-low)*STRIP
                expected.extend((base+l,min(2**25,m-l)) for l in range(0,m,2**25))
        for (start,count),entry in zip(expected,rows["pieces"],strict=True):
            assert entry["file"]==key and entry["start"]==start and entry["length"]==count
            assert 0<=start<start+count<=length
            assert len(bytes.fromhex(entry["sha256"]))==32
            ident = (key,start,count)
            if ident in saved:
                assert saved[ident]==entry["sha256"]
            saved[ident] = entry["sha256"]
    for key in FILES:
        blocks = sorted((a,a+b) for j,a,b in saved if j==key)
        assert all(x[1]<=y[0] for x,y in zip(blocks,blocks[1:]))
    nbytes = sum(k[-1] for k in saved)
    assert nbytes<2_000_000_000
    return len(saved),nbytes


def pulse_grid(d):
    assert np.array_equal(PULSES,np.r_[5:21,48:80,112:144])
    assert np.max(abs(d["center"]-1500-PULSES*89405.7/16))<=.5
    delay = 4.148808e9*67.97*(np.arange(2272.5,2336)**-2-1/2304**2)/16
    assert np.max(abs(SHIFT-delay))<=.5 and np.all(np.diff(SHIFT)<0)
    assert (SHIFT[0],SHIFT[-1])==(93,-89)
    assert np.all(d["channels"][:,0,1::2]==0) and np.all(d["channels"][:,1,::2]==0)
    assert np.all(np.diff(d["center"])>=5587)
    n = d["channels"].sum(axis=2)
    r = np.min(abs(d["x"].astype(complex))*np.sqrt(2*N)/
               np.linalg.norm(d["off"].astype(complex),axis=-1,keepdims=True),axis=1)
    w = np.minimum(1.,r**2/400)
    w[(r<5)|(n.min(axis=1)[:,None]<20)|(100*d["endpoints"].astype(int)>4*n[:,:,None]).any(axis=1)] = 0.
    np.testing.assert_allclose(w,weights(d),rtol=2e-13,atol=2e-13)
    for k,j in enumerate(PULSES):
        assert np.all(d["endpoints"][k]<=4*n[k,:,None])


def direct_forecast(d):
    wt = weights(d)
    m = Match(wt)
    y = np.angle(d["x"].astype(complex))
    z = np.exp(2j*y)
    pairs = z[:,:,:-1]**2*z[:,:,1:].conj()
    pred = {label:(a,b) for label,a,b in m.predict(pairs[None])}
    rng = np.random.default_rng(12095)
    changed = pairs.copy()
    changed[NT:] = np.exp(1j*rng.normal(size=changed[NT:].shape))
    future = next(m.predict(changed[None]))
    for a,b in zip(pred["longitude"],future[1:]):
        np.testing.assert_array_equal(a,b)
    # Independent reference, with an explicit range for each earlier longitude.
    for j in np.flatnonzero(m.template):
        indices = slice(max(0,j-4),min(N-1,j+5))
        v = (pairs[:NT,:,indices]*m.pair[:NT,None,indices]).sum(axis=(0,2))
        np.testing.assert_allclose(np.exp(1j*pred["longitude"][0][0,0,:,j]),v/abs(v),atol=1e-10)
    # Mutating all samples starting at t must leave the forecast at t unchanged.
    for k in range(NT,len(PULSES)):
        eligible = np.flatnonzero(m.selected[k]&(wt[k]>0))
        if not len(eligible):
            continue
        t = int(eligible[len(eligible)//2])
        fresh = y[k].copy()
        fresh[:,t:] = rng.normal(size=fresh[:,t:].shape)
        a = np.exp(2j*fresh)
        q = a[:,:-1]**2*a[:,1:].conj()
        other = tracker.forecast(q,wt[k],N//2)["affine"]
        for left,right in zip(pred["affine"],other):
            np.testing.assert_allclose(left[0,k,:,t],right[:,t],rtol=0,atol=2e-11)
        assert t>=13
    # Compare independent D / E reductions and thresholds on the actual native masks.
    result = m.evaluate(y)
    for key,(a,b) in pred.items():
        first = np.broadcast_to(a[0],y.shape)
        rate = np.broadcast_to(b[0],y.shape)
        for group,s in SEG.items():
            w1,w2,w3,wc = m.support[group]
            assert w1.shape==(32,N) and w2.shape==wc.shape==(32,N-1) and w3.shape==(32,N-2)
            v = y[s]
            for j,power,tw,expect in [(1,2,w2,first[s]),(2,4,w3,3*first[s]+rate[s])]:
                residual = 2*(power*v[:,:,:-j]-v[:,:,j:])-expect[:,:,:-j]
                sums = [np.sum(tw*np.cos(residual[:,k]))/(tw.sum() or 1.) for k in (0,1)]
                col = "one" if j==1 else "two"
                np.testing.assert_allclose(min(sums),result[key][group][col][0],atol=5e-13)


def direct_products(d):
    # Reconstruct each measured channel in independent time order for three rotations.
    r = Reader("obs",False)
    with np.load(HERE/"reference.npz") as f:
        a,b,u,v = f["diff"]
    for j in (0,16,79):
        _,_,_,start,count = list(spans())[j]
        x,end,valid = r.read(start,count)
        for side in (0,1):
            values,flags,bright = [],[],[]
            for ch in np.flatnonzero(d["channels"][j,side]):
                assert valid[ch]
                lo = SHIFT[ch]-SHIFT.min()
                y = x[lo:lo+1024,:,ch]
                aa,bb,cr,ci = (y-y[:128].mean(axis=0)).T
                intensity = aa/a[ch]+bb/b[ch]
                sd = intensity[128:576].std()
                real = (aa/a[ch]-bb/b[ch])/sd
                imag = (2*(cr*u[ch]+ci*v[ch])/np.hypot(u[ch],v[ch])/np.sqrt(a[ch]*b[ch]))/sd
                values.append(real+1j*imag)
                bright.append(intensity/sd)
                flags.append(end[lo+576:lo+1024,:,ch].sum(axis=1))
            p = np.mean(values,axis=0)
            np.testing.assert_allclose(p[128:576],d["off"][j,side],rtol=1e-6,atol=1e-7)
            np.testing.assert_allclose(p[-N:],d["x"][j,side],rtol=1e-6,atol=1e-7)
            np.testing.assert_allclose(np.mean(bright,axis=0)[-N:],d["intensity"][j,side],rtol=1e-6,atol=1e-7)
            np.testing.assert_array_equal(np.sum(flags,axis=0),d["endpoints"][j,side])


def verify(raw=False):
    rule()
    pin("implementation.json",TEST)
    pin("results.json",OUTPUT)
    parts,nbytes = receipts()
    if raw:
        pilot.run()
        reference.run()
        build()
    d = data()
    pulse_grid(d)
    direct_forecast(d)
    if raw:
        direct_products(d)
    info = compare(d)
    print("Verified 80 Vela rotations and all placements.",parts,"distinct ranges,",nbytes,
          "bytes", "rechecked" if raw else "in manifest")
    print(info)


if __name__=="__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--raw",action="store_true")
    verify(cli.parse_args().raw)
