"""Fixed 4 by 4 by 4 grid, frozen before validation."""
import hashlib
import itertools
import json
import time

import numpy as np
from physics import HERE, initial, GPU, metrics


def rank(rows):
    top = max(x["gross"] for x in rows)
    return min([x for x in rows if x["gross"] >= top-1e-6], key=lambda x: (x["s"], x["k"], x["a"]))


def settings():
    return itertools.product([1, 2, 4, 8], [1., 1.25, 1.5, 2.], [1., 1.2, 1.5, 2.])


def main():
    e = GPU()
    z = initial(4096, 3246)
    rows = []
    start = time.perf_counter()
    for s, a, k in settings():
        pars = s, a, k
        x = e.run(z, pars, cycles=32)
        row = dict(s=s, a=a, k=k, **metrics(x, *e.packet(x, pars)))
        rows.append(row)
        print(s, a, k, row["coverage"], row["gross"], row["rms"], flush=True)
    choice = rank(rows)
    b = (json.dumps(rows, indent=2, allow_nan=False)+"\n").encode()
    report = dict(sha256=hashlib.sha256(b).hexdigest(), winner=choice,
                  device=e.device, duration_s=time.perf_counter()-start)
    print(report, flush=True)
    if (HERE/"choice.json").exists():
        assert json.loads((HERE/"choice.json").read_bytes())["winner"] == choice
    else:
        (HERE/"grid.json").write_bytes(b)
        (HERE/"choice.json").write_bytes((json.dumps(report, indent=2, allow_nan=False)+"\n").encode())


if __name__ == "__main__":
    main()
