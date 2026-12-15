"""Audit aggregate statistics offline, then replay measured tests if requested."""
import json
import sys
import hashlib

import numpy as np
import pandas as pd

import deletion
import recovery
import words
from extract import ROOT
from verify_extract import verify


def audit():
    deletion.lock()
    verify()
    scores = pd.read_csv(ROOT/"scores.csv")
    controls = pd.read_csv(ROOT/"controls.csv")
    lookup = pd.read_csv(ROOT/"lookup.csv")
    with np.load(ROOT/"counts.npz") as state:
        for i,row in scores.iterrows():
            key = row.section+"_"+row.method+"_"
            mat,shifts = state[key+"table"],state[key+"shifts"]
            assert mat.shape==(8,8) and mat.min()>=0 and mat.sum()==162
            assert shifts.sum()==np.dot(mat.sum(axis=0),mat.sum(axis=1))
            for k,v in words.assess(mat,shifts).items():
                assert np.isclose(row[k],v)
            if row.method=="maximum":
                assert row.any_tie==0 and row.any_near==row.parkes_near and row.fast_near==0
                assert row.same-row.any_near<=row.guaranteed<=row.same
            for z in controls.query("section==@row.section and method==@row.method").itertuples():
                assert all(getattr(z,k)==v for k,v in words.measures(state[key+z.control]).items())
            for z in lookup.query("section==@row.section and method==@row.method").itertuples():
                d = state[key+("other" if z.other_section else "same")]
                assert d.shape==(20,20) and d.min()>=0 and d.max()<=8
                for k,v in words.frames(d,z.other_section).items():
                    assert getattr(z,k)==v
    assert scores.same.tolist()==[154,160,155,156]
    assert lookup.wrong.sum()==0 and lookup.correct.sum()==76
    single = pd.read_csv(ROOT/"single.csv")
    assert single.disagree.tolist()==[12,14] and single.pulses.sum()==2600
    detail = pd.read_csv(ROOT/"search.csv")
    assert len(detail)==280
    assert np.array_equal(detail.candidates,1301-detail.pulses-(detail.target=="loss").astype(int))
    accepted = (detail.best<=detail.pulses//64) & (detail.runner-detail.best>=3)
    np.testing.assert_array_equal(detail.correct,accepted & (detail.true_errors==detail.best))
    np.testing.assert_array_equal(detail.false,accepted & ~detail.correct)
    np.testing.assert_array_equal(detail.unique_true,(detail.true_errors==detail.best) & (detail.runner>detail.best))
    summary = recovery.summarize(detail)
    pd.testing.assert_frame_equal(summary,pd.read_csv(ROOT/"recovery.csv"),check_dtype=False)
    assert summary.query("pulses==128 and target=='same'").correct.sum()==40
    assert summary.query("target=='loss'").correct.sum()==0 and summary.false.sum()==2
    pos = pd.read_csv(ROOT/"positions.csv")
    total = pd.read_csv(ROOT/"deletion.csv")
    assert len(pos)==1024 and len(total)==32 and pos.trials.sum()==10240 and pos.false.sum()==0
    assert (pos.unique<=pos.possible).all() and (pos.possible<=pos.correct).all()
    assert (pos.correct<=pos.nearest).all() and (pos.nearest<=pos.trials).all()
    mid = pos.lost.between(32,95)
    sel = dict(all=pos.lost>=0,middle=mid,outer=~mid,edge=~pos.lost.between(8,119))
    for q in total.itertuples():
        t = pos[sel[q.region] & (pos.section==q.section) & (pos.method==q.method) & (pos.other==q.other)]
        for col in ["trials","nearest","correct","false","possible","unique"]:
            assert t[col].sum()==getattr(q,col)
    assert total.query("method=='maximum' and region=='middle'").correct.sum()==1273
    assert total.query("method=='maximum' and region=='edge'").correct.sum()==16
    for p,d in json.loads((ROOT/"summary_lock.json").read_text()).items():
        b = (ROOT/p).read_bytes()
        if not p.endswith(".npz"):
            b = b.replace(b"\r\n",b"\n")
        assert hashlib.sha256(b).hexdigest()==d


def algorithms():
    # A slow independent deletion oracle, with all ties checked on synthetic pulses.
    rng = np.random.default_rng(202612)
    for method in ["maximum","median"]:
        y = rng.integers(0,20,size=1300)
        ref = rng.integers(0,8,size=16)
        obs = deletion.affected(y,128,method,10)
        values = deletion.cpu(ref,obs)
        for i in [0,32,63,127]:
            v = np.delete(y,128+i)
            for start in [0,128,1172]:
                d = []
                for g in range(16):
                    restored = np.insert(v[start:start+127],g*8,0).reshape(16,8)
                    if method=="median":
                        z = sum((restored[:,j]>10)*k for j,k in zip([0,3,6],[4,2,1]))
                    else:
                        z = restored.argmax(axis=1)
                    d.append(int(np.count_nonzero(np.delete(z!=ref,g))))
                tied = sum(1<<j for j,t in enumerate(d) if t==min(d))
                assert (min(d)<<16)+tied==values[i,start]
    const = np.zeros(16,dtype=np.uint8)
    np.testing.assert_array_equal(deletion.cpu(const,np.zeros((2,1292),dtype=np.uint8)),65535)


if __name__=="__main__":
    audit()
    algorithms()
    print("Paired-pulse aggregates, all reported frame decisions and synthetic gap tests verified.")
    if "--raw" in sys.argv:
        words.reproduce()
        recovery.run()
        deletion.run(gpu="--gpu" in sys.argv)
        print("Replayed digitization, all measured words and all single-pulse loss placements.")
