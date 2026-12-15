"""One fifth-sign assignment per 16-bit mask. Keep floating comparisons on the host."""
from pathlib import Path
import sys
import hashlib
import json
import numpy as np
import pandas as pd
from time import perf_counter

HERE = Path(__file__).resolve().parent
VELA = HERE.parent/"isolated_peaks"
sys.path.insert(0,str(HERE.parent/"word_channel"))
import channel as c
import parity

MASKS = np.arange(65536,dtype=np.uint32)
PATTERN = MASKS|((MASKS^65535)<<16)
UNIT = 720720
CREDIT = np.array([0]+[UNIT//k for k in range(1,17)],dtype=np.uint32)
SOURCES = ("B1","B2","A","B")
PARITY = sum(1<<j for j,s in enumerate(np.prod(2*c.BITS-1,axis=1)) if s>0)
FILES = ["protocol.md","bank.py","device.py","count.cl","../word_channel/parity_lock.json",
         "../isolated_peaks/linear.npz","../isolated_peaks/peaks.csv","../isolated_peaks/phase.json"]


def pin(create=False):
    parity.pin()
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


def templates():
    # Bits 0 to 15 choose positive endings, bits 16 to 31 negative endings.
    s = np.tile(2*c.BITS-1,(2,1))
    u = c.inverse(np.column_stack((s,np.repeat([1,-1],16))))
    return c.A*c.trajectory(u,4)


def choice(m):
    return np.arange(16)+16*(1-((m>>np.arange(16))&1))


def backgrounds():
    yield from c.blocks()
    p = pd.read_csv(VELA/"peaks.csv")
    p = p[p.keep].reset_index(drop=True)
    with np.load(VELA/"linear.npz") as file:
        a = file["p"][:,0:2]
    h = a[:,0]*a[:,1].conj()
    # Reuse the exact summation order of the Vela measurement.
    z = h[:,::2].sum(axis=1)+h[:,1::2].sum(axis=1)
    for name in ("A","B"):
        mask = p.group==name
        x = z[mask.to_numpy()]
        f = p.loc[mask,"f"].to_numpy()
        for k in range(len(x)//4):
            cut = slice(4*k,4*k+4)
            yield name,k,x[cut],f[cut]


def masks_for_block(book,z,f):
    h = c.emit(book,f)
    observed = np.rad2deg(np.angle(h*z))/2
    ideal = np.rad2deg(np.angle(h))/2
    error = c.distance(observed[:,None]-ideal[None,:])**2
    bit = np.uint32(1)<<np.arange(32,dtype=np.uint32)
    rows = []
    for missing in range(5):
        d = error[:,:,np.arange(1,5)!=missing].sum(axis=2)
        true = np.diag(d)[:,None]
        # Ensure tolerance ties are transitive within the only relevant interval.
        near = np.abs(d-true)<=1.e-9
        high = np.where(near,d,-np.inf).max(axis=1)
        low = np.where(near,d,np.inf).min(axis=1)
        assert np.all(high-low<=1.e-9)
        lower = (d<true-1.e-9)
        assert not (lower&near).any()
        win = np.bitwise_or.reduce(bit*lower,axis=1)
        tie = np.bitwise_or.reduce(bit*near,axis=1)
        rows.append(np.stack((win,tie),axis=1))
    return np.stack(rows)


def jobs():
    book = templates()
    raw = {name:[] for name in SOURCES}
    for name,k,z,f in backgrounds():
        assert k==len(raw[name])
        raw[name].append(masks_for_block(book,z,f))
    for name,allrows in raw.items():
        a = np.stack(allrows)
        assert a.dtype==np.uint32
        for erased,v in ((False,a[:,:1]),(True,a[:,1:])):
            yield name,erased,np.ascontiguousarray(v.reshape(-1,32,2))


def cpu(records):
    # Reject the unselected version of each word. Merge repeated comparison masks.
    bit = np.uint32(1)<<np.arange(32,dtype=np.uint32)
    r = records.copy()
    r[:,:,0] |= np.roll(bit,16)
    v,n = np.unique(r.reshape(-1,2),axis=0,return_counts=True)
    scores = np.zeros(65536,np.uint32)
    for (reject,tie),count in zip(v,n):
        if (reject&(reject>>np.uint32(16)))!=0:
            continue
        take = (PATTERN&reject)==0
        if not take.any():
            continue
        w = np.bitwise_count(PATTERN&tie)
        scores += np.where(take,CREDIT[w]*np.uint32(count),np.uint32(0))
    return scores


def geometry():
    p = templates()
    idx = np.arange(16)[None,:]+16*(1-((MASKS[:,None]>>np.arange(16,dtype=np.uint32))&1))
    i,j = np.triu_indices(16,1)
    out = np.empty((len(MASKS),4))
    nearest = np.zeros((len(MASKS),4),np.int16)
    for k in range(4):
        d = np.linalg.norm(np.delete(p[:,None]-p[None,:],k,axis=-1),axis=-1)
        for start in range(0,len(idx),4096):
            batch = idx[start:start+4096]
            a = d[batch[:,i],batch[:,j]]
            stop = start+len(a)
            out[start:stop,k] = a.min(axis=1)
            nearest[start:stop,k] = (abs(a-out[start:stop,k,None])<=1.e-9).sum(axis=1)
    worst = out.min(axis=1)
    multiplicity = ((abs(out-worst[:,None])<=1.e-9)*nearest).sum(axis=1)
    protected = (MASKS>>8)==((MASKS&255)^255)
    assert np.array_equal(protected,worst>1.e-9)
    np.testing.assert_allclose((p[idx[protected]]**2).mean(axis=1),72.)
    return dict(distances=out,multiplicity=multiplicity,protected=protected)


def build(runner):
    pin()
    buffers = geometry()
    elapsed = 0.
    for name,erased,r in jobs():
        start = perf_counter()
        values = runner(r)
        elapsed += perf_counter()-start
        label = name+("_loss" if erased else "_all")
        assert values.shape==(65536,) and values.dtype==np.uint32
        den = len(r)*16*UNIT
        assert int(values.max())<=den<2**32
        buffers[label] = values
        buffers[label+"_den"] = np.int64(den)
    return buffers,elapsed


def summarize(buffers):
    m = np.flatnonzero(buffers["protected"])
    distances = buffers["distances"][m]
    worst = distances.min(axis=1)
    q = pd.DataFrame(dict(mask=m,worst=worst,nearest=buffers["multiplicity"][m]))
    for name in SOURCES:
        for suff in ("all","loss"):
            k = name+"_"+suff
            q[k] = buffers[k][m]/int(buffers[k+"_den"])
    q["floor"] = q[["B1_loss","B2_loss"]].min(axis=1)
    q["intact"] = q[["B1_all","B2_all"]].min(axis=1)
    pick = q.sort_values(["floor","intact","mask"],ascending=[False,False,True]).iloc[0]
    base = q.loc[q["mask"]==PARITY].iloc[0]
    rows = []
    for name in SOURCES:
        loss,full = name+"_loss",name+"_all"
        diff = pick[loss]-base[loss]
        intact = pick[full]-base[full]
        rows.append(dict(source=name,chosen=int(pick["mask"]),chosen_loss=pick[loss],parity=PARITY,
                         parity_loss=base[loss],delta=diff,all_delta=intact,
                         best=q[loss].max(),better=int((q[loss]>base[loss]+1.e-12).sum()),
                         passing=bool(diff>=.05 and intact>=-.05)))
    return q,pd.DataFrame(rows)


def compare(buffers,create=False):
    f = HERE/"all.npz"
    if create and not f.exists():
        np.savez_compressed(f,**buffers)
    with np.load(f) as old:
        assert set(old)==set(buffers)
        for k,v in buffers.items():
            if k=="distances":
                np.testing.assert_allclose(old[k],v,atol=1.e-10)
            else:
                np.testing.assert_array_equal(old[k],v)
    a,b = summarize(buffers)
    for key,t in (("protected",a),("transfer",b)):
        f = HERE/(key+".csv")
        if create and not f.exists():
            t.to_csv(f,index=False,float_format="%.14g",lineterminator="\n")
        pd.testing.assert_frame_equal(t,pd.read_csv(f),check_dtype=False,
                                      check_exact=False,rtol=1.e-10,atol=1.e-10)
    return a,b


if __name__=="__main__":
    if "--lock" in sys.argv:
        pin(True)
        raise SystemExit
    if "--gpu" in sys.argv:
        from device import Device
        runner = Device()
    else:
        runner = cpu
    data,t = build(runner)
    a,b = compare(data,True)
    print("Counter time in seconds",round(t,5))
    print(a.groupby([a.worst.round(6),"nearest"]).size())
    print(b.round(5).to_string(index=False))
