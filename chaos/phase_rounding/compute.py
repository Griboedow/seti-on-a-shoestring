"""Optional independent OpenCL enumeration of all 2^16 phase-rounding outcomes."""
from pathlib import Path
import sys
import numpy as np

HERE = Path(__file__).resolve().parent
extra = HERE.parent/"word_bank"/"scratch"/"gpu"
if extra.is_dir():
    sys.path.insert(0,str(extra))
import pyopencl as cl


class Exhaustive:
    def __init__(self):
        found = [d for p in cl.get_platforms() for d in p.get_devices(cl.device_type.GPU)
                 if "cl_khr_fp64" in d.extensions and d.max_work_group_size>=256]
        if not found:
            raise RuntimeError("Need an OpenCL GPU with binary64 and 256 threads per group.")
        dev = found[0]
        self.context = cl.Context([dev])
        self.queue = cl.CommandQueue(self.context)
        self.model = dev.name
        self.driver = dev.driver_version
        print("OpenCL",self.model,self.driver,cl.VERSION_TEXT,flush=True)
        prog = cl.Program(self.context,(HERE/"exhaustive.cl").read_text()).build(
            options=["-cl-std=CL1.2"])
        self.kernel = cl.Kernel(prog,"endpoints")
        self.count = 0

    def __call__(self,a,b):
        assert a.shape==b.shape and a.shape[1:]==(2,8)
        arrays = [np.ascontiguousarray(u,dtype=np.complex128) for u in (a,b)]
        inputs = [cl.Buffer(self.context,cl.mem_flags.READ_ONLY|cl.mem_flags.COPY_HOST_PTR,
                            hostbuf=u) for u in arrays]
        result = np.empty((len(a),2),dtype=np.float64)
        buf = cl.Buffer(self.context,cl.mem_flags.WRITE_ONLY,result.nbytes)
        self.kernel(self.queue,(len(a)*256,),(256,),*inputs,buf)
        cl.enqueue_copy(self.queue,result,buf,is_blocking=True)
        self.count += len(a)*65536
        return result
