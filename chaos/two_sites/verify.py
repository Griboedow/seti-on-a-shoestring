"""Offline tests of the two-site comparison, including the two failed checks."""
import hashlib
import json
import sys

import numpy as np

import axis
import compare
import corrected
import joint
import replay
from reduction import HERE, profiles


def digest(b):
    return hashlib.sha256(b.replace(b"\r\n",b"\n")).hexdigest()


def locks():
    for path in ["plan.json","axis_initial.json","axis_lock.json","replay_initial.json","sensitivity_lock.json"]:
        for name,value in json.loads((HERE/path).read_text()).items():
            data = (HERE/name).read_bytes()
            if path=="plan.json" and name=="reduction.py":
                data = data.replace(b"\r\n",b"\n").replace(b"sys.path.pop(0)\n",b"")
                data = data.replace(b"import_fix.json",b"plan.json")
            if path=="axis_initial.json" and name=="axis.py":
                data = data.replace(b"9500",b"15000").replace(b"9501",b"15001").replace(b"7500,",b"12500,")
            if path=="replay_initial.json" and name=="replay.py":
                data = data.replace(b"sensitivity_lock.json",b"replay_lock.json")
                data = data.replace(b'["controls"] == 4',b'["passed"]')
            assert digest(data)==value, (name,path)


def naive(s,tab):
    # Rebuild registration by direct summation for the selected row.
    row = tab["registration"].query("chosen").iloc[0]
    anchor,lag = int(row.anchor),int(row.lag)
    i = np.arange(anchor-16,anchor+17)
    y = [s["wb"][16*k+lag:16*k+lag+16].mean() for k in i]
    np.testing.assert_allclose(np.corrcoef(s["low"][i],y)[0,1],row.rho)
    for (band,stat,shift),q in tab["slots"].groupby(["band","statistic","shift_us"]):
        use = q.eligible.to_numpy()
        blocks = compare.TICKS.reshape(-1,4)
        assert np.array_equal(use,(blocks[:,-1]<anchor-32)|(blocks[:,0]>anchor+32))
        u,v = q.nrt.to_numpy(),q.wb.to_numpy()
        for row in tab["scores"].itertuples():
            if (row.band,row.statistic,row.shift_us)!=(band,stat,shift):
                continue
            left = use.copy()
            right = use.copy()
            if row.mode in ("nrt","both"):
                left &= abs(u)>=5
            if row.mode in ("wb","both"):
                right &= abs(v)>=5
            counts,same = [],[]
            for offset in range(len(u)):
                good = left & np.roll(right,offset)
                counts.append(int(good.sum()))
                same.append(int(((u[good]<0)==(np.roll(v,offset)[good]<0)).sum()))
            n,k = counts[0],same[0]
            assert n==row.n and k==row.same
            ranks = [a*n>=b*k for a,b in zip(same[1:],counts[1:]) if b and 2*b>=n]
            assert len(ranks)==row.controls and sum(ranks)==row.as_good
            assert not row.passed


def main(raw=False):
    locks()
    first = profiles(audit=raw)
    naive(first,compare.tables(first))
    direction,df = axis.audit(raw=raw)
    assert direction=="increasing" and df.highest.max()==93
    s = corrected.corrected(first,raw=raw)
    tab = corrected.retest(s)
    naive(s,tab)
    x = tab["scores"].iloc[:4]
    assert x["n"].tolist()==[233,67,2,2] and x["same"].tolist()==[125,35,1,1]
    trials = replay.test(s)
    table = joint.check(s,trials)
    assert table.iloc[0].secondary_pass and not table.iloc[1].secondary_pass
    assert trials.groupby("gain").nrt_pass.sum().loc[["1","2"]].tolist()==[0,10]
    assert not trials.independent.any()
    assert table.groupby("gain").secondary_pass.sum().loc[["8","16","32","equal"]].tolist()==[0,10,0,10]
    print("Both frequency conventions, receiver-noise axis audit, 80 copies and sparse controls verified.")


if __name__=="__main__":
    main("--raw" in sys.argv)
