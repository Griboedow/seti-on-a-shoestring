"""Equal RMS four-angle encoders with exhaustive payload and erasure accounting."""
from pathlib import Path
import sys
import hashlib
import json
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
SRC = HERE.parent/"source_phase"
sys.path.insert(0,str(HERE.parent/"phase_magnitude"))
from dynamics import inverse, trajectory
FILES = ("protocol.md","channel.py","../source_phase/phase_lock.json","../source_phase/blend_lock.json",
         "../source_phase/fractions.csv","../source_phase/sums.npz","../phase_magnitude/dynamics.py")
BITS = ((np.arange(16)[:,None]>>np.arange(3,-1,-1))&1)
SIMILARITY = 1.-np.mean(BITS[:,None,:]!=BITS[None,:,:],axis=2)
NAMES = ("map","oscillator","binary","cyclic")
A = 12.


def pin(create=False):
    d = {}
    for key in FILES:
        b = (HERE/key).read_bytes()
        if not key.endswith(".npz"):
            b = b.replace(b"\r\n",b"\n")
        d[key] = hashlib.sha256(b).hexdigest()
    f = HERE/"plan.json"
    if create and not f.exists():
        f.write_bytes((json.dumps(d,indent=2)+"\n").encode())
    assert d==json.loads(f.read_text())


def books():
    signs = 2*BITS-1
    x = trajectory(inverse(signs),4)
    osc = np.empty_like(x)
    j = np.arange(16)
    phase = 2*np.pi*(j+.5)/16
    osc[j^(j>>1)] = np.cos(phase[:,None]+np.arange(4)*np.pi/2)
    d = signs*np.where(np.roll(signs,-1,axis=1)>0,1.,3.)/np.sqrt(10.)
    return dict(zip(NAMES,[A*x,A*osc,A*signs/np.sqrt(2.),A*d]))


def distance(x):
    return (x+90.)%180.-90.


def decode(observed,templates,mask):
    # Four unrotated angles are unknown to the receiver. It sees only the
    # already rotated word and the template bank at the specified fraction.
    error = distance(observed[:,None,mask]-templates[None,:,mask])
    cost = np.sum(error*error,axis=-1)
    best = cost<=cost.min(axis=1,keepdims=True)+1.e-9
    weight = best/best.sum(axis=1,keepdims=True)
    return np.trace(weight)/16.,np.sum(weight*SIMILARITY)/16.


def emit(book,f):
    return 1.-f+f*np.exp(2j*np.deg2rad(book))


def ideal():
    rows = []
    for name,p in books().items():
        for slot in range(5):
            mask = np.arange(1,5)!=slot
            word,bit = decode(p,p,mask)
            a = p[:,mask]
            d = np.linalg.norm(distance(a[:,None]-a[None,:]),axis=-1)
            sep = np.min(d[np.triu_indices(16,1)])
            rows.append(dict(code=name,missing=slot,word=word,bit=bit,separation=sep,
                             rms=np.sqrt(np.mean(p**2)),peak=np.abs(p).max()))
    return pd.DataFrame(rows)


def blocks():
    fractions = pd.read_csv(SRC/"fractions.csv")
    with np.load(SRC/"sums.npz") as file:
        for name in ("B1","B2"):
            a = file[name][:,0]
            z = (a[:,0]*a[:,1].conj()).sum(axis=1)
            f = fractions[fractions.burst==name].f.to_numpy()
            assert len(z)==len(f)
            for k in range(len(f)//4):
                t = slice(4*k,4*k+4)
                yield name,k,z[t],f[t]


def run():
    pin()
    rows = []
    pool = books()
    for burst,k,z,local in blocks():
        for model,f in (("full",1.),("quarter",.25),("tenth",.1),("local",local)):
            for name,p in pool.items():
                amp = emit(p,f)
                obs = np.rad2deg(np.angle(amp*z))/2
                template = np.rad2deg(np.angle(amp))/2
                for slot in range(5):
                    w,b = decode(obs,template,np.arange(1,5)!=slot)
                    rows.append(dict(burst=burst,block=k,model=model,code=name,missing=slot,word=w,bit=b))
    return pd.DataFrame(rows)


def report(t):
    keys = ["burst","model","code"]
    a = t.assign(erased=t.missing>0).groupby(keys+["erased","block"],as_index=False)[["word","bit"]].mean()
    q = a.groupby(keys+["erased"],as_index=False).agg(
        blocks=("block","size"),word=("word","mean"),bit=("bit","mean"))
    rows = []
    for burst,g in a.groupby("burst"):
        rng = np.random.default_rng(97027+int(burst[-1]))
        n = g.block.nunique()
        selector = rng.integers(n,size=(1999,n))
        for (model,erased),v in g.groupby(["model","erased"]):
            s = v.pivot(index="block",columns="code",values="word")
            diff = (s["map"]-s["oscillator"]).to_numpy()
            lo,hi = np.quantile(diff[selector].mean(axis=1),[.025,.975])
            rows.append(dict(burst=burst,model=model,erased=erased,delta=diff.mean(),low=lo,high=hi,
                             passed=diff.mean()>=(.05 if erased else -.05)))
    return q,pd.DataFrame(rows)


def write(name,t):
    f = HERE/(name+".csv")
    if not f.exists():
        t.to_csv(f,index=False,float_format="%.14g",lineterminator="\n")
    pd.testing.assert_frame_equal(t,pd.read_csv(f),check_dtype=False,
                                  check_exact=False,rtol=1.e-9,atol=1.e-10)


if __name__=="__main__":
    if "--lock" in sys.argv:
        pin(True)
        raise SystemExit
    a = ideal()
    t = run()
    q,d = report(t)
    for k,v in zip(("ideal","blocks","summary","comparison"),(a,t,q,d)):
        write(k,v)
    print(a.round(5).to_string(index=False))
    print(q[q.model=="local"].round(5).to_string(index=False))
    print(d.round(5).to_string(index=False))
