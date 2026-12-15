"""Validate range separation, reconstructed Stokes clocks and challenge trials."""
from pathlib import Path
import sys
import re
import json
import numpy as np
import pandas as pd
sys.path.insert(0,str(Path(__file__).resolve().parent))
import simulate
import survey
from survey import HERE, FIRST, FIELDS, raw, capture, pin
from receiver import stokes, N


def compare(x,name):
    pd.testing.assert_frame_equal(x,pd.read_csv(HERE/(name+".csv")),check_exact=False,
                                  check_dtype=False,rtol=2.e-6,atol=1.e-10)


def ranges(full):
    spans = {k:[] for k in (7129,7093)}
    total = 0
    for s in "ABC":
        for field in FIELDS:
            rec = pd.read_csv(HERE/f"{s}_{field}_ranges.csv")
            assert len(rec)==32
            for job,r in zip(survey.jobs(s,field),rec.to_dict("records"),strict=True):
                ref,b,c = job
                lo,hi = raw.offsets(*job)
                assert [r[k] for k in ("id","block","channel","first","last","packet")] == [
                    int(ref["id"]),b,c,lo,hi,b*16144 if c==-1 else -1]
                assert re.fullmatch("[0-9a-f]{64}",r["sha256"])
                assert 0<=lo<hi<int(ref["size"])
                spans[r["id"]].append((lo,hi))
                total += hi-lo+1
                if full:
                    assert capture.fetch(job,True)==r
            z = survey.load(s,field)
            assert all(x.shape==(3,2,N) and np.isfinite(x).all() for x in z.values())
            if full:
                original = survey.reduce(s,field)
                for k,v in z.items():
                    np.testing.assert_allclose(v,original[k],rtol=1.e-6,atol=2.e-8)
    assert total==96*(6400+516608)
    for k in ("early","check"):
        for t in pd.read_csv(capture.SCOUT/(k+"_ranges.csv")).itertuples():
            if t.id in spans:
                spans[t.id].append((t.start,t.end))
    for k in "ABC":
        for field in FIELDS:
            old = pd.read_csv(capture.HERE/f"{k}_{field}_ranges.csv")
            for t in old.itertuples():
                if t.id in spans:
                    spans[t.id].append((t.first,t.last))
    for entries in spans.values():
        entries.sort()
        assert all(a[1]<b[0] for a,b in zip(entries,entries[1:]))


def sky():
    table,null = survey.score()
    compare(table,"measurements")
    compare(null,"shifts")
    assert table.w.tolist()==[64]*3 and table.origin.tolist()==[40,24,0]
    assert not table.passed.any() and table.exceed.tolist()==[0,199,11]
    assert (table[["power1","power2"]]>=2).all().all()
    assert len(null)==398 and not null.duplicated(["stage","shift"]).any()
    z = survey.load("A","W3")["1665"][0]
    i,p = stokes(z)
    np.testing.assert_allclose(np.linalg.norm(p,axis=1),1.,atol=1.e-12)
    # A common electric-field phase must cancel out of the receiver.
    phase = np.exp(1j*np.linspace(0,100,N))
    i2,p2 = stokes(z*phase)
    np.testing.assert_allclose(i,i2,atol=1.e-13)
    np.testing.assert_allclose(p,p2,atol=1.e-12)
    changed = z.astype(complex)
    changed[1] *= phase
    i3,p3 = stokes(changed)
    np.testing.assert_allclose(i,i3,atol=1.e-13)
    np.testing.assert_allclose(p[:,0],p3[:,0],atol=1.e-12)
    assert np.mean(abs(p[:,1:]-p3[:,1:]))>.1


def challenges(all_trials):
    pin("challenge.json",simulate.DESIGN)
    before,after = [json.loads((HERE/(k+".json")).read_text()) for k in ("failed_import","challenge")]
    assert [k for k in before if before[k]!=after[k]]==["simulate.py"]
    rows = pd.read_csv(HERE/"trials.csv")
    compare(simulate.summary(rows),"sensitivity")
    assert list(rows[["kind","degree","width","trial"]].itertuples(index=False,name=None))==simulate.jobs()
    assert (rows.acquired==(rows.clock & rows.passed)).all() and len(rows)==961
    assert (rows.errors<=rows.bits).all() and (rows.bits>=0).all()
    assert rows[~rows.acquired].bits.sum()==0
    phase = rows[(rows.degree==90) & rows.kind.isin(["map","random"])]
    lag = abs((phase.origin-phase.start+phase.width/2)%phase.width-phase.width/2)
    assert (phase.fitted==phase.width).all() and (lag==phase.width/2).sum()==82
    assert (phase.acquired==(lag==0)).all()
    assert np.array_equal(rows[(rows.kind=="random")&(rows.degree==90)].passed,
                          rows[rows.kind=="receiver"].passed)
    if all_trials:
        simulate.run()
    else:
        sampled = list(range(0,len(rows),61))+[960]
        repeated = pd.DataFrame([simulate.trial(simulate.jobs()[k]) for k in sampled])
        pd.testing.assert_frame_equal(repeated,rows.iloc[sampled].reset_index(drop=True),
                                      check_dtype=False,check_exact=False,atol=1.e-10,rtol=2.e-6)


if __name__=="__main__":
    ranges("--raw" in sys.argv)
    sky()
    challenges("--all-trials" in sys.argv)
    print("OH polarization verified from 192 disjoint ranges, 398 phase shifts and 961 challenges.")
