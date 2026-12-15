"""Use the shared raw cache, with separate byte receipts and forecast locks."""
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
import sys
import pandas as pd

HERE = Path(__file__).resolve().parent
FIELD = HERE.parent/"pulsar_field"
sys.path.insert(0, str(FIELD))
import acquire
from second import longitude
from field import load, COARSE, NU, T

STAGES = {"G": 64, "H": 264, "I": 550}
acquire.IDX.update(STAGES)
PLAN = ["protocol.md", "ranges.py"] + ["../pulsar_field/"+n for n in
        ["acquire.py", "pilot.py", "field.py", "second.py", "pilot.json", "gate_check.csv"]]
FROZEN = ["plan.json", "measure.py", "G_ranges.csv", "forecast.json", "G_coeff.csv", "G_spin.csv"]


def pin(name, names, create=False):
    f = HERE/name
    values = {n: hashlib.sha256((HERE/n).read_bytes().replace(b"\r\n", b"\n")).hexdigest()
              for n in names}
    if create and not f.exists():
        f.write_bytes((json.dumps(values, indent=2)+"\n").encode())
    assert json.loads(f.read_text()) == values


def get(stage):
    assert stage in STAGES
    pin("plan.json", PLAN, stage == "G")
    if stage != "G":
        pin("lock.json", FROZEN)
    with ThreadPoolExecutor(max_workers=4) as pool:
        frame = pd.DataFrame(pool.map(acquire.request, acquire.jobs(stage, longitude())))
    out = HERE/(stage+"_ranges.csv")
    if out.exists():
        pd.testing.assert_frame_equal(pd.read_csv(out), frame)
    else:
        frame.to_csv(out, index=False, lineterminator="\n")
    print(stage, len(frame), "verified ranges", flush=True)


if __name__ == "__main__":
    for key in sys.argv[1:]:
        get(key)
