"""Measure geometry on the complete native samples, including all short windows."""

import ctypes as ct
import subprocess
from functools import lru_cache

import numpy as np
import pandas as pd

from inputs import CACHE, HERE, centered, load, normalize

COLUMNS = [
    "train_windows",
    "test_windows",
    "both_windows",
    "searches",
    "closed",
    "spread",
    "tilted",
    "anchors",
    "pairs",
    "inject_start",
    "inject_p",
    "start",
    "period",
    "anchor",
    "quality",
    "radius",
    "axis_v",
    "height",
    "usable_test",
    "passed_test",
]


@lru_cache(maxsize=1)
def scanner():
    path = CACHE / "stokes_rotation.so"
    src = HERE / "scan.cpp"
    if not path.exists() or path.stat().st_mtime_ns < src.stat().st_mtime_ns:
        subprocess.run(
            [
                "g++",
                "-std=c++17",
                "-O3",
                "-Wall",
                "-Wextra",
                "-shared",
                "-fPIC",
                str(src),
                "-o",
                str(path),
            ],
            check=True,
        )
    lib = ct.CDLL(str(path))
    ptr = np.ctypeslib.ndpointer(np.float64, flags="C_CONTIGUOUS")
    boolean = np.ctypeslib.ndpointer(np.bool_, flags="C_CONTIGUOUS")
    lib.scan.argtypes = [ct.c_int, ct.c_int, ptr, boolean, ptr]
    lib.scan.restype = None
    return lib.scan


def scan(u, ok):
    c, n = ok.shape
    if u.shape != (c, n, 3) or c not in {1, 8} or n != 1024:
        raise ValueError("expected TPA or Lovell arrays")
    out = np.empty(len(COLUMNS))
    scanner()(c, n, u, ok, out)
    return out


def observations(name, archive=None):
    if archive is None:
        archive = load(name)
    results = []
    for target, file, values, weights in zip(
        archive["star"], archive["name"], archive["raw"], archive["good"], strict=True
    ):
        y, noise = centered(values, weights)
        u, ok = normalize(y, noise)
        out = scan(u, ok)
        results.append([target, file, weights.sum(), ok.sum(), *out])
    table = pd.DataFrame(
        results, columns=["star", "file", "channels", "bins", *COLUMNS]
    )
    for key in COLUMNS:
        if key in ["quality", "radius", "axis_v", "height"]:
            table.loc[table.period < 0, key] = np.nan
        else:
            table[key] = table[key].astype(int)
    table["hit"] = table.passed_test >= 2
    table.to_csv(HERE / f"{name}.csv", index=False, float_format="%.9g")
    print(name, len(table), "profiles")
    for key in [*COLUMNS[:9], "hit"]:
        print(key, table[key].sum(), (table[key] > 0).sum())
    print("injection periods", table.inject_p.value_counts().sort_index().to_dict())
    return table


if __name__ == "__main__":
    for archive in ("Lovell", "TPA"):
        observations(archive)
