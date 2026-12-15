"""Calibrated linear Stokes per channel in the preselected NRT peaks and references."""
import json
import numpy as np
from intensity import HERE, BAD, OFF, PLAN, pin, load, bands, windows, normalize, span

LOCK = ["intensity_lock.json","archive.json","profiles.npz","peaks.csv","protocol.md",
        "reduction.py","forecast.py","../phase_magnitude/experiment.py",
        "../phase_magnitude/dynamics.py"]


def locked(create=False):
    pin("intensity_lock.json",PLAN)
    pin("phase_lock.json",LOCK,create)


def indices(name,profiles):
    left,right = OFF[name]
    start = span(name)[0]
    def blank(idx):
        return left+(idx-start)%(right-left)
    for r,signal,ref in windows(name,profiles):
        if r["keep"]:
            yield ((signal,ref),(blank(signal),blank(ref)))


def measurement(name,x,v):
    y = normalize(name,x[:3])
    p = y[1]+1j*y[2]
    chans = np.hstack(bands(name))
    p = p[chans]
    assert np.isfinite(p).all()
    # peak x [on, off] x [peak, reference] x channel
    return np.array([[[p[:,ids].sum(axis=1) for ids in pair] for pair in both]
                     for both in indices(name,v)])


def products(create=False):
    locked()
    meta = json.loads((HERE/"archive.json").read_text())
    out = {}
    with np.load(HERE/"profiles.npz") as presets:
        for name,x,info in load():
            assert info==meta[name]
            out[name] = measurement(name,x,presets[name])
    f = HERE/"sums.npz"
    if create and not f.exists():
        np.savez_compressed(f,**out)
    with np.load(f) as old:
        for k,x in out.items():
            np.testing.assert_allclose(x,old[k],rtol=1.e-10,atol=1.e-9)
    return out


def combine(name,x):
    i = len(bands(name)[0])
    assert x.shape[1:]==(2,2,sum(map(len,bands(name))))
    z = x[:,:,0]*x[:,:,1].conj()
    return np.stack((z[:,:,:i].sum(axis=-1),z[:,:,i:].sum(axis=-1)),axis=-1)
