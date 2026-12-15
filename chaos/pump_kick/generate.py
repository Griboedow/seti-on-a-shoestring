"""Optional OpenCL regeneration of simulation endpoints for the CPU verifier."""
import argparse
import json
import sys
import time

import numpy as np
from model import HERE, W, BURN, N, decay, initial, packet, residual, stiffness, wrap

local_gpu = HERE.parent/"word_bank"/"scratch"/"gpu"
if local_gpu.is_dir():
    sys.path.insert(0, str(local_gpu))
import pyopencl as cl


class Engine:
    def __init__(self):
        devices = [d for p in cl.get_platforms() for d in p.get_devices(cl.device_type.GPU)
                   if "cl_khr_fp64" in d.extensions]
        if not devices:
            raise RuntimeError("An OpenCL GPU with FP64 support is required for regeneration")
        self.device = devices[0]
        self.context = cl.Context([self.device])
        self.queue = cl.CommandQueue(self.context)
        prog = cl.Program(self.context, (HERE/"cycle.cl").read_text()).build(options=["-cl-std=CL1.2"])
        self.step = cl.Kernel(prog, "advance")
        self.tables = {}

    def buf(self, a, mode):
        return cl.Buffer(self.context, mode | cl.mem_flags.COPY_HOST_PTR, hostbuf=np.ascontiguousarray(a))

    def run(self, z, k=0, rate=128, cycles=1):
        a = np.ascontiguousarray(z, dtype=np.float64)
        assert a.shape == (len(a), 4)
        buf = self.buf(a, cl.mem_flags.READ_WRITE)
        if rate not in self.tables:
            table = np.sin((1.5*W/rate)*np.arange(8*rate+1))
            self.tables[rate] = self.buf(table, cl.mem_flags.READ_ONLY)
        matrices = [v.tobytes() for v in (stiffness(k), decay(W), decay(2*W))]
        for _ in range(cycles):
            self.step(self.queue, (len(a),), None, buf, self.tables[rate], *matrices,
                      np.int32(4*rate), np.float64(1/rate))
        out = np.empty_like(a)
        cl.enqueue_copy(self.queue, out, buf, is_blocking=True)
        assert np.isfinite(out).all()
        return out


def main():
    arg = argparse.ArgumentParser(description=__doc__)
    arg.add_argument("--save", action="store_true", help="Write missing initial simulation results")
    opt = arg.parse_args()
    engine = Engine()
    dev = engine.device
    print(dev.name, dev.driver_version, cl.VERSION_TEXT, flush=True)
    t = time.perf_counter()
    z = engine.run(initial(), cycles=BURN)
    ref = packet(z, engine.run)
    small = packet(z[::32], lambda a, k: engine.run(a, k, 256))
    delta = wrap(residual(small)-residual(ref)[:, ::32])
    elapsed = time.perf_counter()-t
    print("Elapsed seconds, maximum refinement change", elapsed, np.max(abs(delta)), flush=True)
    assert np.max(abs(delta)) < .002
    q = {**ref, "refined": residual(small)}
    info = dict(device=dev.name, driver=dev.driver_version, pyopencl=cl.VERSION_TEXT,
                elapsed_seconds=elapsed, initial_states=N, cycles=BURN,
                steps=(N*(BURN+11)*1024+512*11*2048))
    if opt.save:
        assert not (HERE/"states.npz").exists()
        np.savez_compressed(HERE/"states.npz", **q)
        (HERE/"device.json").write_bytes((json.dumps(info, indent=2)+"\n").encode())
    else:
        with np.load(HERE/"states.npz", allow_pickle=False) as other:
            print("Median endpoint difference after independent burn", np.median(abs(q["z0"]-other["z0"])))
            print("Mean cosine of free residual", np.cos(residual(q)[0]).mean(),
                  np.cos(residual(other)[0]).mean())
            # Long chaotic trajectories need not agree across GPU math libraries.
            local = packet(other["z0"], engine.run)
            assert np.max(abs(wrap(residual(local)-residual(other)))) < 1e-8
            print("Four-slot propagation from the saved initial points agrees.")


if __name__ == "__main__":
    main()
