"""Integrity checks for the archived manifests and derived comparisons.

Run after computing the results. Pass --raw to verify cached cutout and query
checksums against the manifests in this directory.
"""

import argparse
import csv
import hashlib
import json

import numpy as np
import pandas as pd

from forecast import ROOT, SCR


def check_cache():
    for source in [
        "manifest.csv",
        "simultaneous_inputs.csv",
        "wise_inputs.csv",
        "wise_check_inputs.csv",
        "history_source.json",
    ]:
        path = ROOT / source
        if path.suffix == ".json":
            rows = json.loads(path.read_text())
        else:
            with path.open(encoding="utf-8-sig", newline="") as f:
                rows = list(csv.DictReader(f))
        total = 0
        for row in rows:
            if "key" in row:
                p = SCR / "spectra" / (row["key"] + ".fits")
            elif "name" in row:
                p = SCR / ("neowise_" + row["name"] + ".csv")
            elif row["file"] == "wdb.tbl":
                p = SCR / "wdb.tbl"
            else:
                p = SCR / "atlas" / row["file"]
            assert p.stat().st_size == int(row.get("bytes", row.get("size"))), p.name
            assert hashlib.sha256(p.read_bytes()).hexdigest() == row["sha256"], p.name
            total += p.stat().st_size
        print(source, len(rows), "files", total, "bytes verified")


def check_tables():
    record = json.loads((ROOT / "continuum_lock.json").read_text())
    for name, key in [
        ("continuum_fit.csv", "fit_sha256"),
        ("continuum.py", "script_sha256"),
        ("continuum_plan.md", "plan_sha256"),
    ]:
        checksum = hashlib.sha256(
            (ROOT / name).read_bytes().replace(b"\r\n", b"\n")
        ).hexdigest()
        assert checksum == record[key], name

    def read(name):
        return pd.read_csv(ROOT / (name + ".csv"))

    for prefix, name in [("", "manifest"), ("simultaneous_", "simultaneous_inputs")]:
        a = read(prefix + "selection")
        b = read(name)
        assert a.key.is_unique and b.key.is_unique and set(a.key) == set(b.key)
        ab = a.merge(b, on="key", validate="one_to_one")
        assert (ab.url_x == ab.url_y.str.split("?", regex=False).str[0]).all()
    q = read("paired").query("det==6 and use and 4.45<=wave<=4.98")
    for rel, g in q.groupby("release"):
        group = read("summary").query("group==@rel and window=='D6'").iloc[0]
        assert len(g) == group.n >= 7
        assert np.isclose(g.excess.median(), group.excess)
        assert np.isclose((g.excess - g.warm).median(), group.residual_warm)
        print(rel, len(g), "pairs", sum(g.excess > g.warm), "above warmer model")
    z = read("simultaneous").query("use_twin")
    c = read("blend_colors").query("ref=='twin'")
    assert np.allclose(c.main + c.neighbor, c.total)
    assert set(z.key_6) == set(c.key)
    assert (c.fraction_change < 0).all()
    print(len(z), "common D3/D6 fits with negative change in the neighbor fraction")
    blank = read("wise_blanks").query("used and phase==3")["gaussian_6.5_mJy"]
    r = read("wise_summary").query("phase==3 and mode=='gaussian_6.5'").iloc[0]
    assert len(blank) == r.blanks
    assert (blank >= r.target_mJy - r.no_excess_mJy).sum() == r.exceedances
    assert np.isclose(
        1.4826 * np.median(np.abs(blank - np.median(blank))), r.blank_noise_mJy
    )
    print("September blanks", len(blank), "exceedances", r.exceedances)
    h = read("history")
    assert not h.loc[h.rule == "strict", "qualifies"].any()
    print("Checks passed")


if __name__ == "__main__":
    cmd = argparse.ArgumentParser(description=__doc__)
    cmd.add_argument("--raw", action="store_true")
    args = cmd.parse_args()
    check_tables()
    if args.raw:
        check_cache()
