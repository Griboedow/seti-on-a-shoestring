"""Time just the discrete counters and compare every assignment on the host and GPU."""
from time import perf_counter
import platform
import numpy as np
from bank import jobs, pin, HERE
from device import Device


def test():
    pin()
    dev = Device()
    specs = list(jobs())
    # Warm up both implementations before measuring. Retain the full equality check.
    aa = [dev(r) for _,_,r in specs]
    bb = []
    with np.load(HERE/"all.npz") as f:
        for i,(name,loss,_) in enumerate(specs):
            np.testing.assert_array_equal(aa[i],f[name+("_loss" if loss else "_all")])
    print("Processor",platform.processor())
    from bank import cpu
    bb = [cpu(r) for _,_,r in specs]
    for x,y in zip(aa,bb):
        np.testing.assert_array_equal(x,y)
    for name,run in (("CPU",cpu),("GPU",dev)):
        values = []
        for j in range(5):
            start = perf_counter()
            out = [run(r) for _,_,r in specs]
            values.append(perf_counter()-start)
            for x,y in zip(out,bb):
                np.testing.assert_array_equal(x,y)
        print(name,"seconds",np.round(values,6),"median",round(float(np.median(values)),6))
    print("Verified",len(aa)*65536,"integer totals with both counters.")


if __name__=="__main__":
    test()
