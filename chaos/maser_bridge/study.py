"""Revisit the W75N observation with the existing across-packet receiver."""
import csv
import hashlib
import json
from pathlib import Path
import sys
import numpy as np

HERE = Path(__file__).resolve().parent
BASE = HERE.parent/"maser_gap"
sys.path.insert(0,str(HERE.parent/"gap_bridge"))
from receiver import evaluate, support, visibility
from experiment import models, pump

WINDOWS = {"C":0, "D":351, "E":530, "F":700}
CUT, N, EPOCH = 530, 828, 96800.125
PLAN = ["protocol.md","study.py","../gap_bridge/protocol.md","../gap_bridge/receiver.py",
        "../gap_bridge/experiment.py","../gap_clock/signals.py","../gap_clock/pump.npz",
        "../maser_gap/baseline.npz","../maser_gap/repeat_baseline.npz"]+[
        f"../maser_gap/{s}.npz" for s in WINDOWS]
OUTPUT = ["plan.json","coverage.csv","trials.csv","scores.csv","paired.csv"]


def seal(path, files, create):
    out = {}
    for key in files:
        b = (HERE/key).read_bytes()
        if not key.endswith(".npz"):
            b = b.replace(b"\r\n", b"\n")
        out[key] = hashlib.sha256(b).hexdigest()
    f = HERE/path
    if create and not f.exists():
        f.write_bytes((json.dumps(out,indent=2)+"\n").encode())
    assert json.loads(f.read_text()) == out


def visibility_proxy(x):
    z = x[...,0].astype(float)+1j*x[...,1]
    m = z[:,:,:,[0,2,3,1]].reshape(96,2,3,2,2)
    h = m.conj().swapaxes(-1,-2)
    return np.stack([(m@h)[:,:,:,0,1].sum(axis=-1),(h@m)[:,:,:,0,1].sum(axis=-1)],axis=0)


def data():
    feeds = np.full((2,N,13),np.nan+1j*np.nan)
    proxy = np.full((2,N,2),np.nan+1j*np.nan)
    available = np.zeros(N,bool)
    visible = np.zeros(N,bool)
    local = np.flatnonzero(np.arange(128)%4!=2)
    for s,k in WINDOWS.items():
        with np.load(BASE/(s+".npz")) as d:
            ticks = (d["times"]-EPOCH)/4
            assert np.max(abs(ticks-(k+np.arange(128))[:,None]))<.000025
            assert not available[k:k+128].any()
            assert d["valid"].all()
            assert np.array_equal(d["k"][[0,7,8],1],[325,235,415])
            feeds[:,k:k+128] = d["products"][...,2].conj().transpose(1,0,2)
            available[k:k+128] = True
        with np.load(BASE/("baseline.npz" if s=="C" else "repeat_baseline.npz")) as b:
            x = b[s]
            assert x.shape==(96,2,3,4,3) and np.isfinite(x).all() and (x[...,2]>0).all()
            proxy[:,k+local] = visibility_proxy(x)
            visible[k+local] = True
    mask = available & visibility(feeds[:,:,0],feeds[:,available,1:].reshape(2,-1))
    pmask = visible & visibility(proxy[:,:,0],proxy[:,visible,1])
    assert np.all(~pmask | mask)
    return dict(stations=(feeds[:,:,0],mask,{"minus90":feeds[:,:,7],"plus90":feeds[:,:,8]}),
                matched=(feeds[:,:,0],pmask,{"minus90":feeds[:,:,7],"plus90":feeds[:,:,8]}),
                proxy=(proxy[:,:,0],pmask,{"plus90":proxy[:,:,1]}))


def edge_terms(q,t):
    e = 2*q[:,t]+q[:,t+1]
    r = e-4*q[:,t+1]+q[:,t+3]
    b = 2*q[:,t+4]+q[:,t+5]-2*q[:,t+3]-q[:,t+4]
    f = 2*q[:,t+3]+q[:,t+4]-e
    return (r,b,f)


def paired(data):
    u = np.angle(data["matched"][0])
    v = np.angle(data["proxy"][0])
    for key,(sets,_) in zip(("early","late"),support(data["proxy"][1],CUT)):
        t = sets["lag1"]
        for label,x,y in zip(("R","B","F"),edge_terms(u,t),edge_terms(v,t)):
            # Local R exists even if the next packet is absent.
            if label=="R":
                p = sets["packets"]
                x,y = [2*q[:,p]-3*q[:,p+1]+q[:,p+3] for q in (u,v)]
            for j,site in enumerate(("JB","WB")):
                diff = np.rad2deg(np.angle(np.exp(1j*(x[j]-y[j]))))
                yield dict(half=key,site=site,variable=label,n=len(diff),
                           rms_difference_deg=np.sqrt(np.mean(diff**2)),
                           station_center_deg=np.rad2deg(np.angle(np.mean(np.exp(1j*x[j])))),
                           proxy_center_deg=np.rad2deg(np.angle(np.mean(np.exp(1j*y[j])))))


def analyze(d):
    coverage, trials, scores = [], [], []
    def test(name,model,q,mask):
        flags, stats = evaluate(q,mask,CUT)
        n = len(q) if q.ndim==3 else 1
        trials.append(dict(record=name,model=model,simulations=n,
                           **{k:None if a is None else int(a.sum()) for k,a in flags.items()}))
        for half, values in zip(("early","late"),stats):
            scores.append(dict(record=name,model=model,half=half,
                               **{k:np.median(x) if np.isfinite(x).all() else None
                                  for k,x in values.items()}))
    for name,(z,mask,off) in d.items():
        for half,(_,c) in zip(("early","late"),support(mask,CUT)):
            coverage.append(dict(record=name,half=half,**c))
        q = np.angle(z)
        test(name,"sky",q,mask)
        for k,blank in off.items():
            test(name,k,np.angle(blank),mask)
        for model,x in models(N,3508):
            test(name,model,q+x,mask)
        test(name,"pump",q+pump()[:N],mask)
    return coverage,trials,scores,list(paired(d))


def save(file,rows,create):
    path = HERE/file
    if create and not path.exists():
        with path.open("w",newline="") as fp:
            wr = csv.DictWriter(fp,fieldnames=list(rows[0]),lineterminator="\n")
            wr.writeheader()
            wr.writerows(rows)
    with path.open() as fp:
        for x,y in zip(csv.DictReader(fp),rows,strict=True):
            assert list(x)==list(y)
            for k,v in y.items():
                if isinstance(v,(float,np.floating)):
                    np.testing.assert_allclose(float(x[k]),v,rtol=2e-9,atol=2e-9)
                else:
                    assert x[k]==("" if v is None else str(v))


def run(create=False):
    seal("plan.json",PLAN,create)
    d = data()
    result = analyze(d)
    for path,rows in zip(OUTPUT[1:],result,strict=True):
        save(path,rows,create)
    seal("result_lock.json",OUTPUT,create)
    return d,result


if __name__=="__main__":
    run("--create" in sys.argv)
