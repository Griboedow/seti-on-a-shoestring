"""New, disjoint continuous voltage samples on the same pair of OH lines."""
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import sys
import json
import numpy as np
import pandas as pd
from receiver import channels, train, test, N, FS

HERE = Path(__file__).resolve().parent
SCR = HERE/"scratch"
sys.path.insert(0,str(HERE.parent/"drifting_echo"))
import capture
capture.SCR = SCR
raw = capture.raw
FIRST = dict(A=32,B=64,C=112)
FIELDS = ("W3","HIP9480")
LINES = ("1665","1667")
PLAN = ["protocol.md","receiver.py","survey.py","../drifting_echo/capture.py",
        "../maser_targets/source.py","../maser_targets/files.csv","../maser_targets/forecast.json"]
FROZEN = ["plan.json","A_W3.npz","A_W3_ranges.csv","model.json"]


def pin(name,files,create=False):
    d = {}
    for key in files:
        b = (HERE/key).read_bytes()
        d[key] = raw.sha(b if key.endswith(".npz") else b.replace(b"\r\n",b"\n"))
    f = HERE/name
    if not f.exists() and create:
        f.write_bytes((json.dumps(d,indent=2)+"\n").encode())
    assert d == json.loads(f.read_text())


def save(stem,df):
    f = HERE/(stem+".csv")
    if not f.exists():
        df.to_csv(f,index=False,lineterminator="\n",float_format="%.13g")
    pd.testing.assert_frame_equal(df,pd.read_csv(f),check_dtype=False,
                                  check_exact=False,atol=1.e-10,rtol=2.e-6)


def advance(stage):
    return (FIRST[stage]-FIRST["A"])*516608//1024


def jobs(stage,field):
    record = capture.records(field)[3]
    assert int(record["id"]) == {"W3":7129, "HIP9480":7093}[field]
    for k in range(FIRST[stage],FIRST[stage]+16):
        for ch in (-1,7):
            yield record,k,ch


def reduce(stage,field):
    r = capture.records(field)[3]
    chunks = [capture.path(r,k,7).read_bytes() for k in range(FIRST[stage], FIRST[stage]+16)]
    x = raw.decode(b"".join(chunks),True).reshape(N,1024,2)
    result = {}
    for key in LINES:
        info = capture.mixers()[key]
        assert info["channel"]==7 and info["node"]==3
        f = np.array([info[p] for p in ("mixer_hz","guard1_hz","guard2_hz")])
        omega = (-2j*np.pi/raw.FS)*f[:,None]
        w = np.exp(omega*np.arange(1024))/1024
        y = np.einsum("tip,fi->fpt",x,w,optimize=False)
        y *= np.exp(omega[:,None,:]*1024*np.arange(N))
        result[key] = y.astype(np.complex64)
    return result


def load(stage,field):
    with np.load(HERE/f"{stage}_{field}.npz") as z:
        return {key:z[key] for key in LINES}


def acquire(stage,field,offline=False):
    starter = (stage,field)==("A","W3")
    pin("plan.json",PLAN,starter)
    if not starter:
        pin("lock.json",FROZEN)
    SCR.mkdir(parents=True,exist_ok=True)
    with ThreadPoolExecutor(max_workers=4) as pool:
        rows = list(pool.map(lambda j:capture.fetch(j,offline),jobs(stage,field)))
    save(f"{stage}_{field}_ranges",pd.DataFrame(rows))
    got = reduce(stage,field)
    f = HERE/f"{stage}_{field}.npz"
    if not f.exists():
        np.savez_compressed(f,**got)
    for k,v in load(stage,field).items():
        np.testing.assert_allclose(v,got[k],atol=2e-8,rtol=1e-6)
    print(stage,field,len(rows),flush=True)


def fit():
    p = channels(load("A","W3"),0)[1]
    model = train(p)
    f = HERE/"model.json"
    if not f.exists():
        f.write_bytes((json.dumps(model,indent=2)+"\n").encode())
    pin("lock.json",FROZEN,True)
    check = json.loads(f.read_text())
    for k,v in model.items():
        np.testing.assert_allclose(v,check[k],atol=1.e-10,rtol=1.e-6)
    return check


def score():
    pin("plan.json",PLAN)
    pin("lock.json",FROZEN)
    model = fit()
    rows,null = [],[]
    for stage in "ABC":
        out,sim = test(load(stage,"W3"),load(stage,"HIP9480"),model,advance(stage),
                       None if stage=="A" else [160512,ord(stage)])
        rows.append(dict(stage=stage,**out))
        null.extend(dict(stage=stage,**v) for v in sim)
    return pd.DataFrame(rows),pd.DataFrame(null)


if __name__ == "__main__":
    if "fit" in sys.argv:
        acquire("A","W3")
        print(fit())
    if "check" in sys.argv:
        for s in "ABC":
            for field in FIELDS:
                if (s,field)!=("A","W3"):
                    acquire(s,field)
        rows,null = score()
        save("measurements",rows)
        save("shifts",null)
        print(rows.round(5).to_string(index=False))
