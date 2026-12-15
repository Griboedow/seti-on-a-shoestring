"""Recover integer frame starts with one missing pulse, on CPU and optionally OpenCL."""
import hashlib
import json
import sys

import numpy as np
import pandas as pd

import recovery
from words import ROOT, LABELS, source, WEIGHTS

POSITIONS = 1173


def lock(create=False):
    recovery.lock()
    names = ["recovery_lock.json","recovery.csv","deletion.md","deletion.py","rephase.cl"]
    rec = {p:hashlib.sha256((ROOT/p).read_bytes().replace(b"\r\n",b"\n")).hexdigest()
           for p in names}
    path = ROOT/"deletion_lock.json"
    if create and not path.exists():
        path.write_bytes((json.dumps(rec,indent=2,sort_keys=True)+"\n").encode())
    assert json.loads(path.read_text()) == rec


def cpu(ref,words):
    # Dynamic update. Moving the hole adds one pre-gap and drops one post-gap comparison.
    def cost(i,d):
        a = 8*i-d
        return (ref[i]!=words[:,a:a+POSITIONS]).astype(np.int16)
    count = sum(cost(i,1) for i in range(1,16))
    best = count.copy()
    mask = np.ones(best.shape,dtype=np.uint32)
    for i in range(1,16):
        count += cost(i-1,0) - cost(i,1)
        mask[count<best] = 0
        mask[count<=best] |= 1<<i
        np.minimum(count,best,out=best)
    return (best.astype(np.uint32)<<16) | mask


class GPU:
    def __init__(self):
        folder = ROOT.parent/"word_bank"/"scratch"/"gpu"
        if folder.is_dir():
            sys.path.insert(0,str(folder))
        import pyopencl as cl
        dev = next(d for p in cl.get_platforms() for d in p.get_devices(cl.device_type.GPU))
        self.module,self.ctx = cl,cl.Context([dev])
        self.queue = cl.CommandQueue(self.ctx)
        self.program = cl.Program(self.ctx,(ROOT/"rephase.cl").read_text()).build(options=["-cl-std=CL1.2"])
        self.kernel = cl.Kernel(self.program,"rephase")
        print("OpenCL",dev.name,dev.driver_version,cl.VERSION_TEXT,flush=True)

    def __call__(self,ref,words):
        cl = self.module
        assert words.shape[1:]==(1292,) and ref.shape==(16,)
        def read(x):
            return cl.Buffer(self.ctx,cl.mem_flags.READ_ONLY|cl.mem_flags.COPY_HOST_PTR,
                             hostbuf=np.ascontiguousarray(x,dtype=np.uint8))
        out = np.empty((len(words),POSITIONS),np.uint32)
        dst = cl.Buffer(self.ctx,cl.mem_flags.WRITE_ONLY,out.nbytes)
        self.kernel(self.queue,(POSITIONS,len(words)),None,read(ref),read(words),dst)
        cl.enqueue_copy(self.queue,out,dst,is_blocking=True)
        return out


def affected(stream,start,method,threshold):
    ix = np.arange(len(stream)-1)[None,:]
    cuts = start+np.arange(128)[:,None]
    shortened = stream[ix+(ix>=cuts)]
    p = np.lib.stride_tricks.sliding_window_view(shortened,8,axis=1)
    if method=="median":
        v = (p[:,:,[0,3,6]]>threshold).astype(int) @ WEIGHTS
    else:
        v = p.argmax(axis=2)
    return v.astype(np.uint8)


def record(values,start,negative):
    d = values>>16
    first = d.argmin(axis=1)
    n = len(d)
    top = np.partition(d,1,axis=1)
    best,second = top[:,0],top[:,1]
    accept = (best<=2) & (second-best>=3)
    right = (first==start) & (not negative)
    masks = values[np.arange(n),first] & 65535
    correct = accept & right
    truth = 1 << (np.arange(n)//8)
    return dict(nearest=right & (best<second),correct=correct,false=accept & ~right,
                gap_possible=correct & ((masks & truth)>0),gap_unique=correct & (masks==truth))


def trials(x,device):
    m = np.median(x[0],axis=0)
    output = []
    for k,section in enumerate(LABELS,1):
        for method in ["maximum","median"]:
            refs = recovery.all_starts(x[k,:,0],m[0],method,128)
            for negative in [False,True]:
                data = x[3-k if negative else k,:,1]
                for start in range(0,1280,128):
                    v = affected(data,start,method,m[1])
                    ref = refs[start].astype(np.uint8)
                    host = cpu(ref,v)
                    if device is not None:
                        calc = device(ref,v)
                        np.testing.assert_array_equal(host,calc)
                    else:
                        calc = host
                    s = record(calc,start,negative)
                    output.append(pd.DataFrame(dict(section=section,method=method,other=negative,
                                                    start=start,lost=np.arange(128),**s)))
    return pd.concat(output,ignore_index=True)


def summarize(df):
    rows = []
    group = ["section","method","other"]
    for region,t in [("all",df),("middle",df[df.lost.between(32,95)]),
                     ("outer",df[~df.lost.between(32,95)]),("edge",df[~df.lost.between(8,119)])]:
        part = t.groupby(group,as_index=False,sort=False).agg(
            trials=("lost","size"),nearest=("nearest","sum"),correct=("correct","sum"),
            false=("false","sum"),possible=("gap_possible","sum"),unique=("gap_unique","sum"))
        part["region"] = region
        rows.append(part)
    return pd.concat(rows,ignore_index=True)


def run(create=False,gpu=False):
    lock()
    x,_ = source()
    table = trials(x,GPU() if gpu else None)
    if gpu:
        print("Matched",len(table)*POSITIONS,"CPU and GPU start scores and all tied gap masks.")
    # Per-position totals retain the placement counts without storing input words.
    totals = table.groupby(["section","method","other","lost"],sort=False,as_index=False).agg(
        trials=("start","size"),nearest=("nearest","sum"),correct=("correct","sum"),
        false=("false","sum"),possible=("gap_possible","sum"),unique=("gap_unique","sum"))
    summary = summarize(table)
    for name,df in [("positions",totals),("deletion",summary)]:
        path = ROOT/(name+".csv")
        if create and not path.exists():
            df.to_csv(path,index=False,lineterminator="\n")
        pd.testing.assert_frame_equal(df,pd.read_csv(path),check_dtype=False)
    return summary


if __name__=="__main__":
    if "--lock" in sys.argv:
        lock(True)
    else:
        print(run(True,"--gpu" in sys.argv).to_string(index=False))
