"""Fixed-registration copy of one measured profile in off-burst Wb noise."""
import hashlib

import numpy as np
import pandas as pd

from compare import register, average, score, alignment, scale, TICKS, GROUP, FILTERS, STEP
from corrected import corrected
from reduction import HERE, W_OFF, profiles, write_json


def lock(create=False):
    names = ["corrected.py", "corrected_scores.csv", "corrected_registration.csv",
             "corrected_masks.csv", "axis_lock.json", "replay.md", "replay.py"]
    write_json("sensitivity_lock.json",
               {n:hashlib.sha256((HERE/n).read_bytes().replace(b"\r\n",b"\n")).hexdigest()
                for n in names}, create)


def test(series, create=False):
    lock()
    lag, use, fit = register(series)
    a, b = series["low"], series["wb"]
    center = int(fit.anchor.iloc[0])
    x = a[center-16:center+17]
    y = average(b, (center-16)*STEP+lag, 33)
    slope = float(np.polyfit(x,y,1)[0])
    sigma = float(np.concatenate([average(b,i,(j-i)//STEP) for i,j in W_OFF]).std())
    ratio = slope/sigma
    assert slope > 0
    size = len(TICKS)*STEP
    starts = [k for i,j in W_OFF for k in range(i,j-size+1,size)]
    assert len(starts) == 10 and np.diff(starts).min() >= size
    w = FILTERS["curvature"]
    sa, sb = scale(a,w), scale(b,w,True)
    u = a[TICKS].reshape(-1,GROUP) @ w / sa
    rows = []
    for label in ["0","1","2","4","8","16","32","equal"]:
        g = sigma if label == "equal" else slope*int(label)
        for t in starts:
            v = (g*a[TICKS]+average(b,t,len(TICKS))).reshape(-1,GROUP) @ w / sb
            nrt = score(u,v,use,"nrt")
            both = score(u,v,use,"both")
            m = alignment(u,v,use,both["passed"])
            rows.append(dict(gain=label, start=t, slope=slope, sigma=sigma, anchor_ratio=ratio,
                             applied_ratio=g/sigma, n=nrt["n"], same=nrt["same"],
                             nrt_pass=nrt["passed"], wb=m["wb"], both=m["both"],
                             paired=m["same"], jaccard=m["jaccard"], independent=m["independent"]))
    assert score(u,u,use,"nrt")["passed"] and score(u,u,use,"both")["controls"] == 4
    assert alignment(u,u,use,True)["independent"]
    df = pd.DataFrame(rows)
    file = HERE/"replays.csv"
    if create and not file.exists():
        df.to_csv(file,index=False,float_format="%.14g",lineterminator="\n")
    pd.testing.assert_frame_equal(df,pd.read_csv(file),check_dtype=False,
                                  check_exact=False,rtol=1.e-8,atol=1.e-8)
    return df


if __name__ == "__main__":
    df = test(corrected(profiles()),True)
    print(df.groupby("gain",sort=False).agg({"applied_ratio":"mean","same":"sum","nrt_pass":"sum",
        "wb":"median","both":"median","jaccard":"median","independent":"sum"}).to_string())
