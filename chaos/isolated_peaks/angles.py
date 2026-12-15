"""Reduce instrumental linear polarization only after locking the intensity mask and both tests."""
import sys
import numpy as np
import detector
import communication
from intensity import HERE, CLOCK, pin, compare, EDGE, exposures, scaled, windows
from acquire import PLAN, groups, FRAMES

RECIPE = ["cut.json","protocol.md","transfer.md","communication.py","detector.py","angles.py",
          "intensity.npz","exposure.csv","peaks.csv","rotations.csv","metadata.npz","ranges_A.json",
          "ranges_B.json","../word_channel/parity_lock.json","../phase_magnitude/plan.json"]
KEYS = ("sky","directions","offsets","injections","sensitivity","blocks","words","comparisons")


def locked(create=False):
    pin("selection.json",PLAN)
    pin("cut.json",CLOCK)
    communication.parity.pin()
    pin("phase.json",RECIPE,create)


def gates(data):
    for label,seq in FRAMES.items():
        for n in seq:
            i, = np.flatnonzero(data["spin"]==n)
            for row,a,b in windows(label,n,data["v"][i],data["q"][i]):
                if not row["keep"]:
                    continue
                loc = int(a[48])*37
                fa = EDGE[(loc+np.arange(len(a)))%len(EDGE)]
                fb = EDGE[(loc+len(a)+48+np.arange(len(b)))%len(EDGE)]
                yield n,a,b,fa,fb


def reduce(data):
    sums,rates = [],[]
    current = None
    for n,a,b,fa,fb in gates(data):
        if n!=current:
            x,q = scaled(n,4)
            current = n
            p = (x[:,0]-x[:,1])+2j*x[:,2]
        sums.append([p[k].sum(axis=0) for k in (a,b,fa,fb)])
        rates.append(q[np.r_[a,b],2:].mean())
    return dict(p=np.stack(sums),clip=np.array(rates))


def save(create=False):
    locked()
    groups()
    with np.load(HERE/"intensity.npz") as file:
        data = dict(file)
    values = reduce(data)
    path = HERE/"linear.npz"
    if create and not path.exists():
        np.savez_compressed(path,**values)
    with np.load(path) as old:
        for k,v in values.items():
            np.testing.assert_allclose(v,old[k],atol=1.e-10,rtol=1.e-10)


def calibrated(x):
    q = x[:,::2]*x[:,1::2].conj()
    return np.stack((q[:,:,::2].sum(axis=-1),q[:,:,1::2].sum(axis=-1)),axis=-1)


def run():
    locked()
    with np.load(HERE/"intensity.npz") as data:
        events = exposures(data)[0]
    tab = events[events.keep].reset_index(drop=True)
    with np.load(HERE/"linear.npz") as data:
        z = calibrated(data["p"])
        q = data["clip"]
    assert z.shape==(len(tab),2,2)
    return detector.run(tab,z,q)+communication.records(z,tab)


if __name__=="__main__":
    if "--lock" in sys.argv:
        locked(True)
        raise SystemExit
    save(True)
    out = run()
    for k,t in zip(KEYS,out):
        compare(k,t,True)
        if k in ("sky","directions","sensitivity"):
            print(t.round(5).to_string(index=False),flush=True)
        if k in ("words","comparisons"):
            print(t[t.model=="local"].round(5).to_string(index=False),flush=True)
