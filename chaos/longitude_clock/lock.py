"""Pin the pre-score design, existing telescope inputs and numerical implementation."""
import hashlib
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
PARK = HERE.parent / "parkes_count"
PLAN = ("protocol.md", "../parkes_count/gates.npz", "../parkes_count/template.csv",
        "../repeat_sky/J0953_trials.csv", "../repeat_sky/J0953_sky.csv")
CODE = ("plan.json", "lock.py", "measure.py", "search.py", "study.py")


def pin(name, files, create=False):
    rec = {}
    for key in files:
        data = (HERE / key).read_bytes()
        if not key.endswith(".npz"):
            data = data.replace(b"\r\n", b"\n")
        rec[key] = hashlib.sha256(data).hexdigest()
    f = HERE / (name + ".json")
    if create and not f.exists():
        f.write_bytes((json.dumps(rec, sort_keys=True, indent=2) + "\n").encode())
    if rec != json.loads(f.read_text()):
        raise ValueError(f"{name} checksum mismatch")


def check():
    pin("plan", PLAN)
    pin("implementation", CODE)


if __name__ == "__main__":
    pin("plan", PLAN, "--plan" in sys.argv)
    if "--code" in sys.argv:
        pin("implementation", CODE, True)
