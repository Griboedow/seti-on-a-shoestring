"""Intensity and endpoint counts for two time-separated Vela samples."""
import sys
import numpy as np
import pandas as pd
from scipy.ndimage import uniform_filter1d
from scipy.signal import find_peaks
from ranges import HERE, get
from acquire import SPEC, J, HALF_NEW as H, FRAMES, groups, pin
from scout import delay

CLOCK = ["selection.json","intensity.py"]
EDGE = np.r_[:384,2*H-384:2*H]


def raw_series(spin,nprod):
    arrays,quality = [],[]
    for raw,f,o,s,good in get(*SPEC[spin],J):
        assert np.all(good),f"invalid metadata in rotation {spin}"
        a = raw[:,:nprod]
        arrays.append((a.astype(float)-127.5)*s[:nprod]+o[:nprod])
        quality.append((a==0)|(a==255))
    data = np.concatenate(arrays,axis=0)
    sat = np.concatenate(quality,axis=0)
    idx = np.arange(2*H)[:,None]+736+np.rint(delay(f)).astype(int)
    assert idx.min()>=0 and idx.max()<len(data)
    ch = np.arange(8)
    return data[idx,:,ch].transpose(0,2,1),sat[idx,:,ch].transpose(0,2,1)


def scaled(spin,nprod):
    x,q = raw_series(spin,nprod)
    gain = x[EDGE,:2].sum(axis=1).std(axis=0)
    assert np.isfinite(gain).all() and (gain>0.).all()
    return (x-x[EDGE].mean(axis=0))/gain,q


def profile(spin):
    a,q = scaled(spin,2)
    u = a.sum(axis=1)
    v = np.stack((u[:,::2].sum(axis=1),u[:,1::2].sum(axis=1),u.sum(axis=1)))
    v /= v[:,EDGE].std(axis=1,keepdims=True)
    return v.astype(np.float32),q.sum(axis=(1,2)).astype(np.uint8)


def windows(label,spin,v,q):
    lo,hi = H-1800,H+1800
    y = uniform_filter1d(v[2].astype(float),48)
    centers,p = find_peaks(y[lo:hi],height=2.2,prominence=1.25,width=(20,300),distance=240,wlen=601)
    centers += lo
    allowed = np.ones(2*H,bool)
    for k in centers:
        allowed[k-96:k+97] = False
    for i,k in enumerate(centers):
        a = np.arange(k-48,k+48)
        left = np.flatnonzero(allowed[k-360:k])[-96:]+k-360
        right = np.flatnonzero(allowed[k+1:k+361])[:96]+k+1
        b = np.r_[left,right]
        peak = v[:,a].sum(axis=1,dtype=float)
        ref = v[:,b].sum(axis=1,dtype=float)
        cut = (len(left)>=48 and len(right)>=48)
        clip1 = float(q[a].sum()/(16*len(a)))
        clip2 = float(q[b].sum()/(16*max(1,len(b))))
        size = float(min(peak[:2])/np.sqrt(len(a)))
        base = float(min(ref[:2])/np.sqrt(max(1,len(b))))
        f = np.nan
        if len(left) and len(right) and peak[2]>0:
            floor = np.interp(a.mean(),[left.mean(),right.mean()],
                              [v[2,left].mean(dtype=float),v[2,right].mean(dtype=float)])
            f = float(np.clip(1.-len(a)*floor/peak[2],0.,1.))
        ok = bool(cut and size>=10. and base>=8. and max(clip1,clip2)<=.01)
        assert not ok or np.isfinite(f)
        row = dict(group=label,spin=spin,offset=int(k-H),height=y[k],width=p["widths"][i],
                   prominence=p["prominences"][i],left=len(left),right=len(right),peak=size,ref=base,
                   clip_peak=clip1,clip_ref=clip2,f=f,keep=ok)
        yield row,a,b


def products(create=False):
    pin("cut.json",CLOCK)
    groups()
    v,q = zip(*(profile(n) for n in SPEC))
    a = dict(v=np.stack(v),q=np.stack(q),spin=np.array(list(SPEC)))
    f = HERE/"intensity.npz"
    if create and not f.exists():
        np.savez_compressed(f,**a)
    with np.load(f) as old:
        for key,x in a.items():
            np.testing.assert_array_equal(x,old[key])
    return a


def exposures(a):
    rows,spins,stats = [],[],[]
    for label,seq in FRAMES.items():
        for n in seq:
            i, = np.flatnonzero(a["spin"]==n)
            v,q = a["v"][i],a["q"][i]
            r = [x for x,_,_ in windows(label,n,v,q)]
            rows.extend(r)
            spins.append(dict(group=label,spin=n,peaks=len(r),kept=sum(x["keep"] for x in r),
                              max96=uniform_filter1d(v[2].astype(float),96).max(),
                              clipped=q.sum()/(16*2*H)))
        tab = pd.DataFrame([x for x in rows if x["group"]==label])
        good = tab[tab.keep]
        quarter = int((good.f>=.25).sum())
        passed = bool(len(good)>=32 and good.f.median()>=.25 and quarter>=16 and good.spin.nunique()>=16)
        stats.append(dict(group=label,spins=len(seq),selected=len(tab),usable=len(good),
                          active=good.spin.nunique(),median=good.f.median(),quarter=quarter,
                          half=int((good.f>=.5).sum()),short=int(((tab.left<48)|(tab.right<48)).sum()),
                          weak=int(((tab.peak<10)|(tab.ref<8)).sum()),
                          clipped=int(((tab.clip_peak>.01)|(tab.clip_ref>.01)).sum()),passed=passed))
    return pd.DataFrame(rows),pd.DataFrame(spins),pd.DataFrame(stats)


def compare(name,t,create=False):
    f = HERE/(name+".csv")
    if create and not f.exists():
        t.to_csv(f,index=False,float_format="%.14g",lineterminator="\n")
    pd.testing.assert_frame_equal(t,pd.read_csv(f),check_dtype=False,
                                  check_exact=False,rtol=1.e-9,atol=1.e-10)


if __name__=="__main__":
    if "--lock" in sys.argv:
        pin("cut.json",CLOCK,True)
        raise SystemExit
    results = exposures(products(True))
    for k,t in zip(("peaks","rotations","exposure"),results):
        compare(k,t,True)
    print(results[-1].round(5).to_string(index=False))
