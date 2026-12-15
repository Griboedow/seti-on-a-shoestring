"""Compare simultaneous station products with the inter-station visibility."""
import json
import numpy as np
from archive import HERE, manifest, fetch, RECORD, seal, reduction
from measure import STAGES, table, rms, OUTPUT

AUDIT = ["results_lock.json", "orientation.md", "orientation.py"]
FINISH = ["orientation_plan.json", "baseline.npz", "orientation.csv"]


def cross(stage, d):
    chunks = []
    pos = np.flatnonzero(np.arange(16)%4!=2)
    for part in manifest(stage)[1:]:
        data = np.frombuffer(fetch(part, False), dtype=RECORD).reshape(16, 36)
        rows = data[pos,1]
        assert np.all(rows["bl"] == 258)
        chunks.append(rows["vis"][:,d["k"][[0,8]]])
    assert np.array_equal(d["k"][8]-d["k"][0],[90,90,90])
    x = np.concatenate(chunks,axis=0)
    assert x.shape == (96,2,3,4,3)
    return x


def compare(stage, d, x):
    pos = np.flatnonzero(np.arange(128)%4!=2)
    for j,k in enumerate([0,8]):
        a = x[:,j]
        flag = np.isfinite(a).all(axis=(1,2,3)) & (a[...,2]>0).all(axis=(1,2))
        rr,ll,rl,lr = np.moveaxis(a[...,0].astype(float)+1j*a[...,1],2,0)
        proxy = np.stack(((rl*ll.conj()+rr*lr.conj()).sum(axis=1),
                          (rl*rr.conj()+ll*lr.conj()).sum(axis=1)), axis=1)
        station = d["products"][pos,:,k,2]
        other = d["products"][pos,:,k,3]
        valid = flag & d["valid"][pos,:,0].all(axis=1) & d["valid"][pos,:,k].all(axis=1)
        valid &= (abs(station)>0).all(axis=1) & (abs(proxy)>0).all(axis=1)
        valid &= (abs(d["products"][pos,:,0,2])>0).all(axis=1)
        use = np.repeat(valid.reshape(-1,3).all(axis=1),3)
        for i,name in enumerate(("JB","WB")):
            z,y = station[use,i],proxy[use,i]
            e = np.angle(y*z.conj())
            rev = np.angle(y*z)
            delta = np.angle(np.exp(1j*(e.reshape(-1,3)@[2,-3,1])))
            yield dict(stage=stage, offset=90*j, site=name, frames=len(e)//3,
                       same_deg=rms(np.rad2deg(e)), opposite_deg=rms(np.rad2deg(rev)),
                       residual_difference_deg=rms(np.rad2deg(delta)),
                       duplicate_error=rms(z-other[use,i])/rms(z) if len(z) else None,
                       passed=bool(len(e)>=72 and rms(np.rad2deg(e))<10))


def audit(create=False, raw=False):
    seal("results_lock.json",OUTPUT)
    seal("orientation_plan.json",AUDIT,create)
    data = {s:reduction(s,json.loads((HERE/"feature.json").read_text())["center"]) for s in STAGES}
    path = HERE/"baseline.npz"
    if create and not path.exists():
        np.savez_compressed(path,**{s:cross(s,d) for s,d in data.items()})
    rows = []
    with np.load(path) as arrays:
        for s,d in data.items():
            x = arrays[s]
            if raw:
                np.testing.assert_array_equal(x,cross(s,d))
            rows.extend(compare(s,d,x))
    table("orientation.csv",rows,create)
    seal("orientation_lock.json",FINISH,create)
    return rows


if __name__=="__main__":
    for row in audit(True):
        print(row)
