"""Post hoc signed overlap diagnostic for sparse masks."""
import numpy as np
import pandas as pd

from compare import register, average, score, scale, TICKS, GROUP, FILTERS, STEP, N
from reduction import HERE, profiles
from corrected import corrected
import replay


def summary(u,v,use):
    # Anchor guards travel with the corresponding series.
    idx = (np.arange(N)[None,:] - np.arange(N)[:,None]) % N
    valid = use[None,:] & use[idx]
    a = np.where(np.abs(u)>=5,np.sign(u),0).astype(int)[None,:]
    b = np.where(np.abs(v)>=5,np.sign(v),0).astype(int)[idx]
    num = (valid*a*b).sum(axis=1)
    den = (valid & ((a!=0) | (b!=0))).sum(axis=1)
    d = np.maximum(1,den)
    rank = int((num*d[0]>=num[0]*d).sum())/N
    match = score(u,v,use,"both")
    n,k = match["n"],match["same"]
    assert 2*k-n == num[0]
    masks_ok = n>=24 and 5*k>=4*n and 5*n>=4*den[0]
    return dict(n=n, same=k, union=int(den[0]), original_controls=match["controls"],
                signed_overlap=num[0]/d[0], rank=rank, masks_ok=bool(masks_ok),
                secondary_pass=bool(masks_ok and 5*match["minority"]>=n and rank<=.01))


def check(s, trials, create=False):
    a,b = s["low"],s["wb"]
    lag,use,_ = register(s)
    w = FILTERS["curvature"]
    sa,sb = scale(a,w),scale(b,w,True)
    u = a[TICKS].reshape(-1,GROUP)@w/sa
    real = average(b,lag+STEP*TICKS[0],len(TICKS)).reshape(-1,GROUP)@w/sb
    rows = [dict(gain="perfect",start=-1,**summary(u,u,use)),
            dict(gain="observed",start=-1,**summary(u,real,use))]
    for r in trials.itertuples():
        y = average(b,r.start,len(TICKS)) + r.sigma*r.applied_ratio*a[TICKS]
        tab = summary(u,y.reshape(-1,GROUP)@w/sb,use)
        assert tab["n"] == r.both and tab["same"] == r.paired
        rows.append(dict(gain=r.gain,start=r.start,**tab))
    path = HERE / "joint.csv"
    df = pd.DataFrame(rows)
    if create and not path.exists():
        df.to_csv(path,index=False,float_format="%.14g",lineterminator="\n")
    pd.testing.assert_frame_equal(df,pd.read_csv(path),check_dtype=False,
                                  check_exact=False,rtol=1.e-8,atol=1.e-8)
    return df


if __name__ == "__main__":
    s = corrected(profiles())
    df = check(s,replay.test(s),True)
    print(df.groupby("gain",sort=False).agg({"signed_overlap":"median","masks_ok":"sum",
                                            "secondary_pass":"sum","rank":"median"}))
