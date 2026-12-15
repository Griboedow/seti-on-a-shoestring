"""Reproduce the phase and amplitude tests and check the photon path identities."""
import sys
import numpy as np
import pandas as pd
import reader
import photon_test
import moments
from moments import HERE, OLD, save


def audit():
    photon_test.locked()
    meta = pd.read_csv(HERE/"visits.csv")
    assert len(meta)==7 and meta.counts.sum()==9308580 and meta.spins.sum()==9472
    assert (meta["empty"]==0).all()
    later = meta[meta.stage!="A"]
    assert later.counts.sum()==6560612 and later.spins.sum()==6101
    for row,z,g,idx,b,first,lag in reader.visits():
        previous = pd.read_csv(OLD/(row.stage+"_blocks.csv"))
        old = previous[(previous.obsid==row.obsid)&(previous.usable==1)]
        assert len(first)==row.blocks==len(old)
        with np.load(OLD/(row.stage+"_pulses.npz")) as f:
            v = f["pulses"]
        hist = np.concatenate([v[j.offset:j.offset+j.spins] for j in old.itertuples()])
        with np.load(HERE/"moments.npz") as f:
            counts = f["n"+str(row.obsid)]
        np.testing.assert_array_equal(hist.sum(axis=-1),counts)
        assert np.all(abs(z)<=counts[:,:,None]+1.e-7)
        assert np.array_equal(b[lag],b) and np.array_equal(np.sort(lag),np.arange(len(lag)))
        assert np.all(idx<=15) and np.all(idx[first]==0)
        for k in range(len(first)):
            use = b==k
            n = int(use.sum())
            np.testing.assert_array_equal(idx[use],np.arange(n)%16)
            np.testing.assert_array_equal(lag[use],first[k]+(np.arange(n)+7)%n)
            assert len(np.unique(g[use]))==(n+15)//16
        phase = np.arange(16)[:,None]*2*np.pi*np.array([1.,2.])/16
        phi = np.exp(1j*phase)
        # Use the measured 16-bin histograms only for an independent integer-shift identity.
        for shift in (-2,1,3):
            np.testing.assert_allclose(np.roll(hist,shift,axis=2)@phi,
                                       (hist@phi)*phi[shift],atol=1.e-9)
        for gen,factor in reader.generate(row.obsid,0,g,idx,22.5):
            if gen=="map":
                source = factor
                q = z*source
                np.testing.assert_allclose(q[:,:,1]*q[:,:,0].conj()**2,
                                           z[:,:,1]*z[:,:,0].conj()**2,atol=1.e-8)
            if gen=="split":
                np.testing.assert_allclose(factor/abs(factor),source,atol=1.e-10)
                delta = np.angle(source[:,0,0])
                np.testing.assert_allclose(abs(factor[:,0,1]),np.cos(2.*delta),atol=1.e-10)
                np.testing.assert_allclose(np.angle((z*factor)*np.conj(z*source)),0.,atol=1.e-9)
    # Exact average over all 16 paths on four toy events.
    weights = (np.arange(16)[:,None]>>np.arange(4))&1
    y = np.exp(1j*np.array([.37,.94,2.1,4.7]))
    for d in (.1,.38,.77,1.56):
        mix = y.sum()+(np.exp(2j*d)-1.)*(weights@y)
        np.testing.assert_allclose(mix.mean(),np.exp(1j*d)*np.cos(d)*y.sum())
        np.testing.assert_allclose(np.mean(abs(mix-mix.mean())**2),len(y)*np.sin(d)**2)
    a,b,c = reader.run()
    d = reader.summarize(c)
    for k,v in zip(("sky","directions","trials","summary"),(a,b,c,d)):
        save(k,v)
    assert len(c)==7*3*(32*6+1) and not a.joint.any()
    a,t = photon_test.run()
    s = photon_test.summarize(t)
    for k,v in zip(("raw_angles","photon_trials","photon_summary"),(a,t,s)):
        save(k,v)
    assert len(t)==7*2*2*8
    assert (s[s.scale==45].correct==8).all() and abs(t.variance_ratio.mean()-1.)<.02
    if "--raw" in sys.argv:
        moments.run()
        photon_test.generate()
    print("NICER profiles, unbinned harmonics, map forecasts and photon-level alternatives verified.")


if __name__=="__main__":
    audit()
