"""Repeated checks of the frozen design, reductions and numerical tables."""
import hashlib
import json
import math
from pathlib import Path

HERE = Path(__file__).resolve().parent


def same(value, expected, tol=1e-10):
    if isinstance(expected, dict):
        assert value.keys() == expected.keys()
        for key in expected:
            same(value[key], expected[key], tol)
    elif isinstance(expected, list):
        for v, w in zip(value, expected, strict=True):
            same(v, w, tol)
    elif isinstance(expected, float):
        assert math.isclose(value, expected, rel_tol=tol, abs_tol=tol), (value, expected)
    else:
        assert value == expected, (value, expected)


def pin(name):
    for path, digest in json.loads((HERE/(name+".json")).read_bytes()).items():
        b = (HERE/path).read_bytes()
        if not path.endswith((".npz", ".png")):
            b = b.replace(b"\r\n", b"\n")
        assert hashlib.sha256(b).hexdigest() == digest, path


def record(name, rows, create):
    out = HERE/(name+".json")
    text = json.dumps(rows, default=lambda v:v.item(), indent=2, allow_nan=False)
    if create and not out.exists():
        out.write_bytes((text+"\n").encode())
    same(json.loads(text), json.loads(out.read_bytes()))
