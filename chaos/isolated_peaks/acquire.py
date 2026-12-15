"""Acquire short intervals of the second P981 file. Keep all detected samples private to the cache."""
import sys
import hashlib
import json
from ranges import HERE, manifest
from p981 import BLOCK, NROW
from pilot import PHASE, P0

HALF_NEW = 2560
FRAMES = {"A":range(168,232),"B":range(252,316)}
J = slice(212,220)
SPEC = {n:(1,PHASE+P0*n-NROW*BLOCK-HALF_NEW-736,2*HALF_NEW+736+1888)
        for group in FRAMES.values() for n in group}
PLAN = ["acquire.py","p981.py","ranges.py","scout.py","pilot.py","timing.md","intensity.md",
        "window_plan.md","pilot_ranges.json","centering.json","centering.npz","sweep.npz"]


def pin(name,files,create=False):
    d = {}
    for key in files:
        b = (HERE/key).read_bytes()
        if not key.endswith(".npz"):
            b = b.replace(b"\r\n",b"\n")
        d[key] = hashlib.sha256(b).hexdigest()
    f = HERE/name
    if create and not f.exists():
        f.write_bytes((json.dumps(d,indent=2)+"\n").encode())
    assert d==json.loads(f.read_text())


def groups(offline=True):
    pin("selection.json",PLAN)
    for label,group in FRAMES.items():
        rows = manifest("ranges_"+label,[SPEC[n] for n in group],offline)
        print(label,len(rows),sum(q["count"] for q in rows),flush=True)


if __name__=="__main__":
    if "--lock" in sys.argv:
        pin("selection.json",PLAN,True)
        raise SystemExit
    groups("--offline" in sys.argv)
