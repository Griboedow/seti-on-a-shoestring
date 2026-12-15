"""Optional OpenCL integer counter. The default verifier needs NumPy only for counting."""
from pathlib import Path
import sys
import numpy as np
from bank import HERE, CREDIT

if (HERE/"scratch"/"gpu").is_dir():
    sys.path.insert(0,str(HERE/"scratch"/"gpu"))
import pyopencl as cl


class Device:
    def __init__(self):
        gpus = [d for p in cl.get_platforms() for d in p.get_devices(cl.device_type.GPU)]
        if not gpus:
            raise RuntimeError("No OpenCL GPU found. Use python bank.py for CPU replay.")
        self.ctx = cl.Context([gpus[0]])
        self.queue = cl.CommandQueue(self.ctx)
        self.name = gpus[0].name
        print("OpenCL",self.name,gpus[0].driver_version,cl.VERSION_TEXT,flush=True)
        self.program = cl.Program(self.ctx,(HERE/"count.cl").read_text()).build(options=["-cl-std=CL1.2"])
        self.kernel = cl.Kernel(self.program,"sum_credit")
        self.credit = cl.Buffer(self.ctx,cl.mem_flags.READ_ONLY|cl.mem_flags.COPY_HOST_PTR,hostbuf=CREDIT)

    def __call__(self,r):
        assert r.shape[1:]==(32,2) and r.dtype==np.uint32 and r.flags.c_contiguous
        out = np.empty(65536,dtype=np.uint32)
        src = cl.Buffer(self.ctx,cl.mem_flags.READ_ONLY|cl.mem_flags.COPY_HOST_PTR,hostbuf=r)
        dst = cl.Buffer(self.ctx,cl.mem_flags.WRITE_ONLY,out.nbytes)
        self.kernel(self.queue,out.shape,None,src,self.credit,np.uint32(len(r)),dst)
        cl.enqueue_copy(self.queue,out,dst,is_blocking=True)
        return out
