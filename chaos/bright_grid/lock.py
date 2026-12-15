"""Local reproducibility records for the design and receiver."""
from pathlib import Path
import hashlib
import json
import sys

HERE = Path(__file__).resolve().parent
PLAN = ("protocol.md", "../repeat_sky/linear.npz", "../repeat_sky/phases.py",
        "../source_phase/archive.json", "../source_phase/intensity.py",
        "../sector_sky/experiment.py", "../sector_reference/angles.py")
CODE = ("plan.json", "selection.json", "lock.py", "exposure.py", "receiver.py", "study.py")


def pin(name, files, create=False):
    rec = {}
    for key in files:
        blob = (HERE / key).read_bytes()
        if not key.endswith(".npz"):
            blob = blob.replace(b"\r\n", b"\n")
        rec[key] = hashlib.sha256(blob).hexdigest()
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
