"""Audit the archived 16-bin histograms and preserve unbinned NICER spin phasors."""
from pathlib import Path
import sys
import hashlib
import json
import numpy as np
import pandas as pd
from astropy.io import fits

HERE = Path(__file__).resolve().parent
OLD = HERE.parent/"xray_pulses"
sys.path.insert(0,str(OLD))
import fold
PLAN = ["protocol.md","split.md","moments.py","reader.py","../xray_pulses/lock.json",
        "../phase_magnitude/dynamics.py"]
PLAN += ["../xray_pulses/"+s+"_"+k for s in "ABCD" for k in ("manifest.csv","blocks.csv","pulses.npz")]


def pin(create=False):
    d = {}
    for key in PLAN:
        b = (HERE/key).read_bytes()
        if not key.endswith(".npz"):
            b = b.replace(b"\r\n",b"\n")
        d[key] = hashlib.sha256(b).hexdigest()
    f = HERE/"plan.json"
    if create and not f.exists():
        f.write_bytes((json.dumps(d,indent=2)+"\n").encode())
    assert d==json.loads(f.read_text())


def photons(row):
    stage = row.stage
    meta = pd.read_csv(OLD/(stage+"_manifest.csv")).set_index("obsid")
    f = OLD/"scratch"/(str(row.obsid)+".evt.gz")
    with f.open("rb") as stream:
        assert hashlib.file_digest(stream,"sha256").hexdigest()==meta.loc[row.obsid,"sha256"]
    with fits.open(f,memmap=False) as ff:
        e,w = ff["EVENTS"],ff["GTI"]
        assert e.header["OBJECT"]==row.name
        assert e.header["TIMESYS"]=="TT" and e.header["TIMEUNIT"]=="s"
        pi = e.data["PI"]
        use = (pi>=100)&(pi<1000)
        t = e.data["TIME"][use]+e.header.get("TIMEZERO",0)
        d = e.data["DET_ID"][use].astype(int)%2
        gti = np.stack((w.data["START"],w.data["STOP"]),axis=-1)+w.header.get("TIMEZERO",0)
    return t,d,gti


def extract(row):
    t,d,intervals = photons(row)
    blocks = pd.read_csv(OLD/(row.stage+"_blocks.csv"))
    blocks = blocks[blocks.obsid==row.obsid]
    with np.load(OLD/(row.stage+"_pulses.npz")) as data:
        prior = data["pulses"]
    p0 = fold.P0[row.name]
    for g,v in blocks.groupby("gti"):
        start,stop = intervals[g]
        edges = np.linspace(start,stop,int(np.ceil((stop-start)/(160*p0)))+1)
        assert len(edges)==len(v)+1
        for r,a,b in zip(v.itertuples(),edges[:-1],edges[1:]):
            if not r.usable:
                continue
            assert np.isclose(a,r.start,rtol=0.,atol=2.e-6)
            i,j = np.searchsorted(t,[a,b])
            p = p0/(1+np.linspace(-.003,.003,121)[r.frequency_index])
            assert abs(p-r.period)<1.e-12
            phase = (t[i:j]-a)/p-r.phase_shift
            good = (phase>=0)&(phase<r.spins)
            phase = phase[good]
            det = d[i:j][good]
            code = np.floor(phase*16).astype(int)*2+det
            bins = np.bincount(code,minlength=r.spins*32).reshape(-1,16,2).transpose(0,2,1)
            np.testing.assert_array_equal(bins,prior[r.offset:r.offset+r.spins])
            spin = np.floor(phase).astype(int)
            key = spin*2+det
            count = bins.sum(axis=-1)
            assert count.sum()==r.counts
            def integrate(h):
                rad = (phase-spin)*(2*np.pi*h)
                real = np.bincount(key,weights=np.cos(rad),minlength=r.spins*2)
                imag = np.bincount(key,weights=np.sin(rad),minlength=r.spins*2)
                return (real+1j*imag).reshape(-1,2)
            totals = np.stack([integrate(h) for h in (1,2)],axis=-1)
            yield totals,count


def save(name,t,create=False):
    f = HERE/(name+".csv")
    if create and not f.exists():
        t.to_csv(f,index=False,float_format="%.14g",lineterminator="\n")
    pd.testing.assert_frame_equal(t,pd.read_csv(f),check_dtype=False,
                                  check_exact=False,rtol=1.e-9,atol=1.e-10)


def run(create=False):
    pin()
    rows = []
    data = {}
    for row in pd.read_csv(OLD/"selection.csv").itertuples():
        groups = list(extract(row))
        moments,count = (np.concatenate(q) for q in zip(*groups))
        labels = np.repeat(np.arange(len(groups)),[len(q[0]) for q in groups])
        n = str(row.obsid)
        data["z"+n],data["n"+n],data["b"+n] = moments,count,labels
        rows.append(dict(name=row.name,obsid=row.obsid,stage=row.stage,blocks=len(groups),spins=len(labels),
                         counts=int(count.sum()),empty=int(np.sum(count.min(axis=1)==0))))
    f = HERE/"moments.npz"
    if create and not f.exists():
        np.savez_compressed(f,**data)
    with np.load(f) as old:
        assert set(old)==set(data)
        for k,v in data.items():
            np.testing.assert_allclose(v,old[k],atol=1.e-9,rtol=1.e-10)
    t = pd.DataFrame(rows)
    save("visits",t,create)
    return t


if __name__=="__main__":
    if "--lock" in sys.argv:
        pin(True)
        raise SystemExit
    print(run(True).to_string(index=False))
