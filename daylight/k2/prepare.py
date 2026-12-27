"""Use identical accepted long cadences in each of the two K2 reductions."""

import re
import subprocess
import warnings
from hashlib import sha256

import numpy as np
import pandas as pd
import requests
from acquire import OLD, ROOT, SCR, file

START = 3346.5
BINS = 269
QUARTER = 0.25


def previous():
    """Conservative exclusion list. All literal nine-digit EPIC-like IDs."""
    target = ROOT / "crossfield.csv"
    if target.exists():
        return set(pd.read_csv(target).epic)
    doc = OLD / "scratch/k2c17p"
    if not doc.exists():
        r = requests.get("https://arxiv.org/pdf/1806.03127v1", timeout=40)
        r.raise_for_status()
        doc = SCR / "crossfield.pdf"
        doc.write_bytes(r.content)
    assert (
        sha256(doc.read_bytes()).hexdigest()
        == "58f5604e152c72975f11c78279e8fc0c2fb321a9fc9457b76a42edb0b6c36645"
    )
    text = subprocess.check_output(["pdftotext", "-layout", doc, "-"]).decode()
    names = sorted({int(x) for x in re.findall(r"(?<!\d)2\d{8}(?!\d)", text)})
    assert 212813907 in names
    pd.DataFrame({"epic": names}).to_csv(target, index=False)
    return set(names)


def binning(epic):
    with np.load(file(epic)) as z:
        t = z["time"]
        valid = (z["quality"] == 0) & np.isfinite(t)
        for key in ["sap", "pdc"]:
            valid &= np.isfinite(z[key]) & (z[key] > 0)
        idx = np.floor((t[valid] - START) / QUARTER).astype(int)
        assert np.all(np.diff(idx) >= 0) and np.all((idx >= 0) & (idx < BINS))
        cnt = np.bincount(idx, minlength=BINS).astype("int16")
        j = np.arange(len(idx)) - np.repeat(np.cumsum(cnt) - cnt, cnt)
        v = np.full((4, BINS, 14), np.nan)
        for k, col in enumerate(("sap", "pdc", "x", "y")):
            v[k, idx, j] = z[col][valid]
    with warnings.catch_warnings():
        warnings.filterwarnings("ignore", "All-NaN slice encountered")
        m = np.nanmedian(v, axis=-1)
        m[:, cnt < 6] = np.nan
        center = np.nanmedian(m, axis=1)
    m[:2] /= center[:2, None]
    m[2:] -= center[2:, None]
    return cnt.astype("uint8"), m.astype("float32"), center, len(t)


def run():
    skip = previous()
    inputs = pd.read_csv(ROOT / "archive.csv").query('status=="ok"')
    d = inputs.merge(pd.read_csv(OLD / "stars.csv.gz"), on="epic", validate="1:1")
    assert len(d) == len(inputs) and (d.campaign == 17).all()
    counts, curves, center, total = map(np.asarray, zip(*(binning(e) for e in d.epic)))
    d = d[["epic", "ra", "dec", "kp", "visits", "crowd", "cdpp", "cached"]].copy()
    d["known"] = d.epic.isin(skip)
    d["rows"] = total
    d["cadences"] = counts.sum(axis=1)
    d["bins"] = (counts >= 6).sum(axis=1)
    for k, key in enumerate(["sap", "pdc", "x", "y"]):
        a = curves[:, k, :].astype(float)
        d[key + "_center"] = center[:, k]
        with warnings.catch_warnings():
            warnings.filterwarnings("ignore", "All-NaN slice encountered")
            d[key + "_scatter"] = 1.4826 * np.nanmedian(
                abs(a - np.nanmedian(a, axis=1)[:, None]), axis=1
            )
    d["quiet"] = (d.bins >= 160) & (d.sap_scatter <= 0.02) & (d.pdc_scatter <= 0.01)
    d["eligible"] = ~d.known & d.quiet
    d.to_csv(ROOT / "targets.csv", index=False)
    np.savez_compressed(
        ROOT / "bins.npz",
        epic=d.epic.values,
        counts=counts,
        curves=curves,
        bkjd=START + QUARTER * np.arange(BINS),
    )
    print(
        "K2 target flow",
        len(d),
        d.known.sum(),
        (d.bins >= 160).sum(),
        d.quiet.sum(),
        d.eligible.sum(),
    )
    print(d.groupby(["cached", "known"]).eligible.agg(["size", "sum"]))


if __name__ == "__main__":
    run()
