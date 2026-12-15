"""Check the exact masks, phase signs, independent filter fit, and optional full replay."""
import itertools
import json
import sys
import numpy as np
import pandas as pd

from responses import HERE,SECTIONS,DATES,layout,pack,save,plan,pin
import comparisons as c
from witness import receipt,record


def tests():
    # Binary roll enumeration independent of the hypergeometric formula.
    for n in range(1,8):
        bits = np.array(list(itertools.product([0,1],repeat=n)))
        for j,k in itertools.product(range(n+1),repeat=2):
            other = bits[bits.sum(axis=1)==k]
            hits = (other==(np.arange(n)<j)).sum(axis=1)
            ref = np.bincount(hits,minlength=n+1)/len(hits)
            np.testing.assert_allclose(ref,c.exact(n,j,k))
    rng = np.random.default_rng(108)
    a = rng.normal(size=(4,81,8,2))
    p,t = a[0]+1j*a[1],a[2]+1j*a[3]
    for b in (8,16):
        for phi in [1,-1,1j,-1j]:
            idx = [np.exp(2j*np.pi/b*np.rint(np.angle(z)*b/(2*np.pi))) for z in [p,phi*t]]
            np.testing.assert_allclose(c.cosine(p,phi*t,b),(idx[0].conj()*idx[1]).real,atol=2.e-15)
    s = c.totals(p,t)
    for k,v in c.totals(p,-t).items():
        np.testing.assert_array_equal(v,1-s[k])
    z = p.conj()*t
    for bit in [1,-1]:
        turn = np.exp(1j*bit*np.pi/4*np.array([1,-1]))
        np.testing.assert_allclose(c.hand(z*turn),1j*bit*c.hand(z),atol=1.e-12)
    np.testing.assert_array_equal(c.split(z).shape,[81,2])
    blank = np.arange(194,dtype=float)
    blank[0] = .999
    blank[-1] = 192.003
    blank[43] = 42.002
    x,_ = layout(DATES[0],"confirmation",blank)
    assert np.flatnonzero(x.excluded).tolist()==[0,41,42,191]


def check_fit(signals,y):
    # SVD of the original tall-sample matrix, independent of the Gram matrix fit.
    for joint in (0,1):
        for hand in (0,1):
            pick = slice(None) if joint else slice(hand,hand+1)
            x = signals[:12,:,0,pick].astype(complex).transpose(1,0,2,3).reshape(3,-1,500)
            u = np.linalg.svd(x[0],full_matrices=False)[0][:,0]
            u *= np.exp(-1j*np.angle(u[abs(u).argmax()]))
            h = np.stack([u.conj()@a for a in x])
            h /= np.linalg.norm(h,axis=-1,keepdims=True)
            out = np.sum(signals[12:,:,0,hand].astype(complex)*h.conj()[None],axis=-1)
            np.testing.assert_allclose(out,y[:,joint,:,0,hand],atol=2.e-6,rtol=2.e-6)


def check_bounds(p,t):
    # Give all sixteen maps both sign choices on exactly the same primal data.
    key = 2*(p.real>0)+(t.real>0)
    vals = []
    for mask in range(16):
        right = ((mask>>key)&1).sum()+(((mask>>(key^1))&1)==0).sum()
        vals.append(right/(2*key.size))
    np.testing.assert_allclose(max(vals),c.local_bound(p,t)["bound"])


def check_data(part,raw=False):
    receipt(part)
    if raw:
        record(part)
    info,v = pack(part,raw=raw)
    with np.load(HERE/(part+"_sample.npz")) as f:
        frames = []
        for day in DATES:
            t = f["t"+str(day)]
            s,groups = layout(day,part,t)
            frames.append(s)
            for j,tr,va in groups:
                assert len(tr)==12 and np.all(tr//32==j-1) and np.all(va//32==j)
                assert (tr.max()<va.min()) and s.trained[tr].all() and s.test[va].all()
                assert not s.excluded[np.r_[tr,va]].any()
            if part=="development":
                other = pd.read_csv(HERE.parent/"reference_age"/"layout.csv")
                ref = other[(other.mjd==day)&(other["index"]>=640)&(other["index"]<2560)]
                np.testing.assert_allclose(ref.utc_s,s.utc,rtol=0.,atol=1.e-7)
        save(part+"_layout",pd.concat(frames,ignore_index=True))
        np.testing.assert_array_equal(info["index"].to_numpy()[:3],f["index"][12:])
        check_fit(f["signals"],v[:3])
    assert not info.duplicated(["index","mjd"]).any()
    assert not (info.excluded|info.pilot|info.trained).any()
    for name,tab in c.analyze(info,v,part).items():
        save(part+"_"+name,tab)
    for day,rows in info.groupby("mjd",sort=False):
        for j in range(2):
            p,t,b = v[rows.index,j].transpose(1,0,2,3)
            check_bounds(p,t)
            check_bounds(p,b)
            if j==0:
                decisions = c.totals(p,t)
                changed = np.sum(decisions["weighted8"]!=decisions["full"])
                counts = {"development":(82,79),"confirmation":(7,9)}
                assert changed==counts[part][DATES.index(day)]


def inputs(raw=False):
    import gather
    import hand_ranges as hr
    gather.audit()
    data = json.loads(gather.CHECKS.read_text())
    assert data["files"]==gather.source_lock() and len(data["data"])==16
    rows = pd.read_csv(HERE/"ranges.csv").sort_values("start")
    assert rows.sha256.str.fullmatch("[0-9a-f]{64}").all()
    # The earlier ZIP trailer contains the final 3,137 bytes of the last data stream.
    overlap = (rows.start+rows.bytes).to_numpy()[:-1]-rows.start.to_numpy()[1:]
    assert np.all(overlap[:-1]<=0) and overlap[-1]==3137
    last,trailer = rows.fillna("").iloc[-2:].itertuples(index=False)
    assert trailer.member=="central directory" and trailer.start+trailer.bytes==hr.TOTAL
    if raw:
        def chunk(r):
            return hr.cached(r.prior,r.start,r.bytes).read_bytes()
        assert chunk(last)[-3137:]==chunk(trailer)[:3137]
    assert rows[rows.prior.fillna("")==""].bytes.sum()==6190452264


if __name__=="__main__":
    plan()
    tests()
    inputs("--raw" in sys.argv)
    for part in SECTIONS:
        check_data(part,"--raw" in sys.argv)
    print("Both hands, pilot masks, independent SVD filters and phase choices verified.")
