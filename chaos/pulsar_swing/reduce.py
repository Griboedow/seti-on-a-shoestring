"""Reduce only the declared passband into pulse and earlier blank profiles."""
import json
import sys
import numpy as np
from archive import HERE, Reader, SHIFT, GROUPS, CHANNELS, compare, pin
from pilot import PLAN, PILOT
from collect import SPEC, spans
from reference import CHECK, REF

RULE = ["protocol.md","reduce.py","windows.json","reference_lock.json",
        "../sector_track/tracker.py","../sector_track/protocol.md",
        "../sector_reference/angles.py","../bright_grid/exposure.py"]
MEASURED = ["protocol.json","observation_ranges.json","profiles.npz"]
N = 448
NT = 16
PULSES = np.array([n for cohort in GROUPS.values() for n in cohort])


def rule(create=False):
    for name,keys in [("intake",PLAN),("pilot_lock",PILOT),("diode_plan",CHECK),
                      ("reference_lock",REF),("windows",SPEC)]:
        pin(name+".json",keys)
    assert json.loads((HERE/"reference.json").read_bytes())["accepted"]
    assert json.loads((HERE/"pilot.json").read_bytes())["timing"]["qualified"]
    pin("protocol.json",RULE,create)


def pulse(x,clip,valid,ref):
    # Dequantization is applied before time alignment, including any crossed row boundary.
    indices = np.arange(1024)[:,None]+SHIFT[None,:]-SHIFT.min()
    y = x[indices,:,np.arange(64)].transpose(2,0,1)
    ends = clip[indices,:,np.arange(64)].sum(axis=2)
    y -= y[:,:128].mean(axis=1,keepdims=True)
    a,b,u,v = ref["diff"]
    use = valid&ref["channels"]
    a,b = np.where(use,a,1.),np.where(use,b,1.)
    rotation = np.exp(-1j*np.angle(u+1j*v))
    aa,bb = y[0]/a,y[1]/b
    cross = 2*(y[2]+1j*y[3])/np.sqrt(a*b)
    intensity = aa+bb
    p = aa-bb+1j*(cross*rotation).real
    no_phase = aa-bb+1j*cross.real
    sd = intensity[128:128+N].std(axis=0)
    use &= (sd>0)&np.isfinite(sd)
    out = []
    for side in (0,1):
        m = use&(CHANNELS%2==side)
        assert m.any()
        def mean(z):
            return (z[:,m]/sd[m]).mean(axis=1)
        v = mean(p)
        out.append(dict(x=v[-N:].astype('c8'),off=v[128:128+N].astype('c8'),
                        bare_u=mean(no_phase.imag)[-N:].astype('f4'),
                        intensity=mean(intensity)[-N:].astype('f4'),
                        channels=m,endpoints=ends[-N:,m].sum(axis=1).astype('u1')))
    return {k:np.stack([t[k] for t in out]) for k in out[0]}


def build(create=False):
    rule()
    src = Reader("obs",False)
    with np.load(HERE/"reference.npz") as f:
        ref = dict(f)
    outputs = []
    for _,n,center,start,count in spans():
        assert n==PULSES[len(outputs)]
        outputs.append(pulse(*src.read(start,count),ref))
    src.close("observation")
    result = {k:np.stack([t[k] for t in outputs]) for k in outputs[0]}
    result["rotation"] = PULSES
    result["center"] = np.array([s[2] for s in spans()])
    compare("profiles.npz",result,create)
    pin("measurements.json",MEASURED,create)


def data():
    rule()
    pin("measurements.json",MEASURED)
    with np.load(HERE/"profiles.npz") as f:
        d = dict(f)
    np.testing.assert_array_equal(d["rotation"],PULSES)
    np.testing.assert_array_equal(d["center"],[s[2] for s in spans()])
    for name in ("x","off","intensity","bare_u","endpoints"):
        assert d[name].shape==(len(PULSES),2,N) and np.isfinite(d[name]).all()
    assert d["channels"].shape==(len(PULSES),2,64)
    assert not (d["channels"][:,0]&d["channels"][:,1]).any()
    return d


def weights(d,mode="primary"):
    x,off = [d[k].astype(complex) for k in ("x","off")]
    sigma = np.sqrt(np.mean(abs(off)**2,axis=2,keepdims=True)/2)
    assert np.all(sigma>0)
    r = np.min(abs(x)/sigma,axis=1)
    n = d["channels"].sum(axis=-1)
    admit = (n.min(axis=1)>=20)[:,None]&(r>=5)
    frac = d["endpoints"]/(4*n[:,:,None])
    if mode=="primary":
        admit &= frac.max(axis=1)<=.01
    elif mode=="strict":
        admit &= frac.max(axis=1)==0
    else:
        assert mode=="all"
    return np.where(admit,np.minimum(1.,(r/20)**2),0.)


if __name__=="__main__":
    if "--lock" in sys.argv:
        rule(True)
    else:
        build(True)
