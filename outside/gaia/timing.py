"""Reconstruct BJD at the WISE scans and compare them to the optical observations."""
from pathlib import Path
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent
PROJECT = ROOT.parents[1]
C = pd.read_csv(PROJECT/"epoch/fits.csv").query(
    "mode=='joint' and band=='rv' and not elliptic").iloc[0]
TRIALS = pd.read_csv(PROJECT/"pair/clock/clocks.csv")
TRIALS = TRIALS.query("family=='orbit' or (family=='annual' and offset==-2)")
W = pd.read_csv(PROJECT/"floor/target.csv").sort_values("mjd").reset_index(drop=True)
W["visit"] = (W.mjd.diff()>10).cumsum()
turns = (W.mjd + 2400000.5 - C.epoch)/C.period
W["bjd"] = C.epoch + (np.rint(turns-W.phase)+W.phase)*C.period
assert abs(W.bjd-2400000.5-W.mjd).max()<.01
assert len(W)==316 and len(W[W.run=="neo"])==289


def save(x, name):
    pd.DataFrame(x).to_csv(ROOT/f"{name}.csv", index=False, float_format="%.15g")


def matches(t):
    delta = t.t_g.to_numpy()[:,None]-W.bjd.to_numpy()
    near = abs(delta).argmin(axis=1)
    summary = t[["transit_id","group","t_g"]].reset_index(drop=True).copy()
    summary["scan"] = W.scan_id.to_numpy()[near]
    summary["visit"] = W.visit.to_numpy()[near]
    summary["days_after"] = delta[np.arange(len(t)),near]
    i,j = np.where(abs(delta)<=1)
    pairs = pd.DataFrame(dict(transit_id=t.transit_id.to_numpy()[i],
                              group=t.group.to_numpy()[i], t_g=t.t_g.to_numpy()[i],
                              scan=W.scan_id.to_numpy()[j], visit=W.visit.to_numpy()[j],
                              t_w2=W.bjd.to_numpy()[j], minutes_after=1440*delta[i,j]))
    save(summary,"nearest")
    save(pairs,"within_day")
    print(summary.loc[summary.days_after.abs().idxmin()])
    for days in [15/1440,C.period,1]:
        a=pairs[abs(pairs.minutes_after)<=1440*days]
        print(days,len(a),a.transit_id.nunique(),a.group.nunique(),a.visit.nunique())


if __name__=="__main__":
    d = pd.read_csv(ROOT/"epochs.csv")
    matches(d[d.source=="photometry"])
