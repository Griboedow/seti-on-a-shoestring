"""Audit measured powers, timing and phase codes, with optional raw telescope files."""
import hashlib
import json
import sys

import numpy as np
import pandas as pd

import archive
import baseline
import checks
import fold
import longitude
import power
import timing
from power import HERE


def digest(path):
    b = path.read_bytes()
    if path.suffix!=".npz":
        b = b.replace(b"\r\n",b"\n")
    return hashlib.sha256(b).hexdigest()


def receipts(create=False):
    items = sorted([*HERE.glob("*.csv"),HERE/"sums.json",HERE/"gates.npz",
                    HERE/"longitude_lock.json",HERE/"archive.py"])
    values = {p.name:digest(p) for p in items}
    path = HERE/"analysis_lock.json"
    if create and not path.exists():
        path.write_bytes((json.dumps(values,indent=2,sort_keys=True)+"\n").encode())
    assert values==json.loads(path.read_text())


def chronology(data,raw=False):
    a,b = fold.amplitudes(data)
    assert a.shape==b.shape==(len(data["centers"]),2)
    assert np.isfinite(a).all() and np.isfinite(b).all()
    curve = pd.read_csv(HERE/"offset.csv")
    assert len(curve)==len(a)-3899 and curve.chosen.sum()==1
    k = int(curve.rho.argmax())
    assert curve.chosen[k] and (curve.start==np.arange(len(curve))).all()
    s = pd.read_csv(HERE/"agreement.csv")
    shifts = pd.read_csv(HERE/"lags.csv")
    for row in s.itertuples():
        t = shifts[(shifts.section==row.section)&(shifts.source==row.source)]
        assert len(t)==11 and row.lag==t.loc[t.rho.idxmax(),"lag"]
        ok = row.full>=.70 and min(row.first,row.second)>=.55 and abs(row.control)<=.15 and row.lag==0
        assert ok==row.passed
        if row.section=="after":
            assert row.start==np.searchsorted(data["centers"][k:k+3900],fold.SEAM)
    assert s[s.section.isin(["B","C"])].n.sum()==5200
    values = pd.read_csv(HERE/"reference.csv")
    np.testing.assert_array_equal(values.passed,values.maxima>=.9*values.words)
    if raw:
        timing.decisions(data)
    print("Fixed period, template and published sequence alignment decisions verified.")


def main(raw=False,gpu=False):
    if not __debug__:
        raise ValueError("Use Python without optimization")
    receipts()
    power.pin()
    longitude.lock()
    checks.unpack(gpu)
    data = fold.cached()
    if raw:
        archive.verify()
        sums = power.reduce(gpu,full=True)
        fold.inputs(sums)
        checks.mock()
    chronology(data,raw)
    checks_table,_ = baseline.diagnostic(data,raw=raw)
    local = checks_table.query("method=='local'")
    assert local.query("window=='control'").rho.abs().max()<.05
    assert local.query("window=='on'").rho.min()>.90
    a,b,c,d = longitude.run()
    assert len(a)==6 and len(b)==8 and len(c)==18 and len(d)==6
    assert (a.n==1300).all() and (c.n==16).all()
    assert (d.bits==d.words*7).all()
    print("All pulse longitudes, displacement controls and phase-code replays verified.")


if __name__=="__main__":
    main("--raw" in sys.argv,"--gpu" in sys.argv)
