"""Reduce the fixed Parkes files to interleaved unsigned power streams."""
from pathlib import Path
import sys
import hashlib
import json

import numpy as np
import pandas as pd
from archive import PATHS,NROW,TABLE,STRIDE,META,BLOCK,DT,integrity

HERE = Path(__file__).resolve().parent
SCR = HERE/"scratch"
NROWS = sum(NROW)-1   # Keep one full lookahead row for all dispersion trials.
CH = np.arange(7,121)
F = 1496.5 - (4*CH+1.5)*.5
DELAY = np.rint(4148.808*2.97052*(F**-2-1496.5**-2)/DT).astype(np.int32)
BYTE = np.arange(256)
LUT = sum((BYTE>>s)&3 for s in (0,2,4,6)).astype(np.uint8)


def pin(create=False):
    rec = {p:hashlib.sha256((HERE/p).read_bytes().replace(b"\r\n",b"\n")).hexdigest()
           for p in ["protocol.md","sum.cl","power.py","fold.py","timing.py",
                     "../paired_pulses/audit.json","../paired_pulses/words.py"]}
    path = HERE/"plan.json"
    if create and not path.exists():
        path.write_bytes((json.dumps(rec,indent=2,sort_keys=True)+"\n").encode())
    assert json.loads(path.read_text()) == rec


def save(name,df,create=False):
    path = HERE/(name+".csv")
    if create and not path.exists():
        df.to_csv(path,index=False,float_format="%.14g",lineterminator="\n")
    pd.testing.assert_frame_equal(df,pd.read_csv(path),check_dtype=False,
                                  check_exact=False,rtol=2.e-8,atol=2.e-8)
    return df


def inputs():
    assert 0<=DELAY.min() and DELAY.max()<BLOCK
    arrays = []
    for i,(path,n) in enumerate(zip(PATHS,NROW)):
        digest = integrity(i,path)
        print(path.name,digest,flush=True)
        a = np.memmap(path,dtype=np.uint8,mode="r")
        def field(start,cols,dtype):
            return np.ndarray((n,cols),dtype,buffer=a,offset=TABLE+start,
                              strides=(STRIDE,np.dtype(dtype).itemsize))
        np.testing.assert_allclose(field(16,1,">f8")[:,0],(np.arange(n)+.5)*BLOCK*DT,
                                   rtol=0,atol=2.e-6)
        np.testing.assert_allclose(field(8,1,">f8"),BLOCK*DT,rtol=0,atol=1.e-7)
        np.testing.assert_array_equal(field(100,512,">f8"),
                                      np.tile(1496.5-.5*np.arange(512),(n,1)))
        assert np.all(field(4196,512,">f4")[:,28:-28]==1)
        arrays.append(field(META,BLOCK*128,"u1"))
    return arrays


def cpu(data):
    n = len(data)-BLOCK
    out = np.zeros((n,2),dtype=np.uint16)
    for j,(freq,d) in enumerate(zip(CH,DELAY)):
        out[:,j%2] += LUT[data[d:d+n,freq]]
    return out


class GPU:
    def __init__(self):
        folder = HERE.parent/"word_bank"/"scratch"/"gpu"
        if folder.is_dir():
            sys.path.insert(0,str(folder))
        import pyopencl as cl
        dev = next(d for p in cl.get_platforms() for d in p.get_devices(cl.device_type.GPU))
        self.module,self.ctx = cl,cl.Context([dev])
        self.queue = cl.CommandQueue(self.ctx)
        self.program = cl.Program(self.ctx,(HERE/"sum.cl").read_text()).build(options=["-cl-std=CL1.2"])
        self.kernel = cl.Kernel(self.program,"align")
        self.offset = cl.Buffer(self.ctx,cl.mem_flags.READ_ONLY|cl.mem_flags.COPY_HOST_PTR,hostbuf=DELAY)
        print("OpenCL",dev.name,dev.driver_version,cl.VERSION_TEXT,flush=True)

    def __call__(self,data):
        cl = self.module
        out = np.empty((len(data)-BLOCK,2),np.uint16)
        src = cl.Buffer(self.ctx,cl.mem_flags.READ_ONLY|cl.mem_flags.COPY_HOST_PTR,hostbuf=data)
        dst = cl.Buffer(self.ctx,cl.mem_flags.WRITE_ONLY,out.nbytes)
        self.kernel(self.queue,(len(out),),None,src,self.offset,dst)
        cl.enqueue_copy(self.queue,out,dst,is_blocking=True)
        return out


def reduce(gpu=False,full=False):
    pin()
    arrays = inputs()
    device = GPU() if gpu else None
    y = np.empty((BLOCK*NROWS,2),np.uint16)
    for j in range(0,NROWS,128):
        k = min(j+128,NROWS)
        pieces = [arrays[0][j:k+1],arrays[1][max(0,j-NROW[0]):max(0,k+1-NROW[0])]]
        buf = np.concatenate(pieces,axis=0).reshape(-1,128)
        assert len(buf)==(k+1-j)*BLOCK and buf.flags.c_contiguous
        out = cpu(buf) if device is None else device(buf)
        if device is not None and full:
            np.testing.assert_array_equal(cpu(buf),out)
        r = np.linspace(0,len(out)-1,97,dtype=int)
        packed = buf[r[:,None]+DELAY[None,:],CH]
        codes = np.stack([(packed>>i)&3 for i in [6,4,2,0]],axis=-1)
        check = codes.reshape(len(r),57,2,4).sum(axis=(1,3))
        np.testing.assert_array_equal(out[r],check)
        y[j*BLOCK:k*BLOCK] = out
    assert y.max()<=3*228
    return y


if __name__=="__main__":
    if "--lock" in sys.argv:
        pin(create=True)
    else:
        a = reduce("--gpu" in sys.argv,"--full" in sys.argv)
        print(a.shape,hashlib.sha256(a.tobytes()).hexdigest())
        np.save(SCR/"sums.npy",a)
