"""Numerical, archive and aggregate checks for the same-exposure experiment."""

import argparse
import hashlib

import numpy as np
import pandas as pd

from archive import path
from ensemble import center, huber
from select_field import ROOT, TARGET
from series import COEFF, SIGNS, TERMS, blocks, record, target_quarter


def synthetic():
    a = np.full((30, 301), 2.0)
    a[:7, 0] = np.nan
    a[:6, 1] = np.nan
    median, count, frac = center(a, 24)
    assert np.isnan(median[0]) and median[1] == 2 and frac[1] == 1 and count[1] == 24
    x = np.sin(np.arange(2000) / 15)
    y = 0.9 * x - 0.1
    hide = np.zeros(len(y), dtype=bool)
    hide[130:200] = True
    y[hide] += 30
    intercept, slope, n = huber(x, y, hide)
    assert np.allclose([intercept, slope, n], [-0.1, 0.9, 1930])
    w = np.zeros((4, 40))
    for j in range(4):
        w[j, 10 * j : 10 * j + 5] = 1
    raw = np.arange(40, dtype=float)
    raw[4] = np.nan
    assert np.isclose(record(w, raw, 0.8)["coverage"], 0.8)
    assert np.isnan(record(w, raw)["contrast"])
    assert np.isfinite(record(w, raw, 0.8)["contrast"])
    # For a noiseless affine trend the median residual depends only on
    # the time displacement of the surviving samples, including even counts.
    cad = np.arange(-24, 25)
    valid = cad >= -5
    y = -115.0 * cad + 33.0
    assert y[24] - np.median(y[valid]) == 115.0 * np.median(cad[valid])
    print("PASS threshold, finite coverage, gain fit outside hidden exposures")


def data():
    assert len(COEFF[COEFF.direct > 0]) == 58
    a = pd.read_csv(ROOT / "target.csv")
    pdc = a[a.field == "PDC"]
    assert np.isclose(pdc.contrast.sum(), 69.2770159635108, atol=1.0e-7, rtol=0.0)
    assert np.isclose(
        a[a.field == "SAP"].contrast.sum(), 61.50110038891654, atol=1.0e-7, rtol=0.0
    )
    assert np.isclose((pdc[TERMS].sum().values @ SIGNS), pdc.contrast.sum())
    comp = pd.read_csv(ROOT / "cohort.csv")
    assert comp.kepid.is_unique and TARGET not in comp.kepid.values
    dl = pd.read_csv(ROOT / "downloads.csv")
    assert dl.shape[0] == 146
    h = pd.read_csv(ROOT / "arms.csv")
    assert np.allclose(h[TERMS].values @ SIGNS, h.contrast, equal_nan=True)
    raw = pd.read_csv(ROOT / "transplant.csv")
    assert (
        raw.loc[raw.usable, "nleft"].min() >= 8
        and raw.loc[raw.usable, "nright"].min() >= 8
    )
    for b in ["PDC", "SAP"]:
        rows = h[(h.field == b) & h.group.eq("local") & h["mask"].eq("matched")]
        for ep in [2, 3, 9, 10]:
            r = rows[rows.episode == ep].set_index("source")
            assert np.isclose(
                r.loc["target", "contrast"] - r.loc["median", "contrast"],
                r.loc["unit", "contrast"],
            )
    print(
        "PASS target recovery, complete cohort, signs, exposed controls and trend guard"
    )


def intervention():
    f = pd.read_csv(ROOT / "example.csv")
    v = (
        pd.read_csv(ROOT / "counterfactual.csv")
        .query("kic==2302548 and episode==3")
        .iloc[0]
    )
    assert v.complete
    pos = f.direct > 0
    for name in ["quality", "transit"]:
        actual = np.average(
            f.loc[pos, name + "_residual"], weights=f.loc[pos, "direct"]
        )
        key = "matched" if name == "transit" else "quality"
        assert abs(actual - v[key + "_direct_ppm"]) < 1.0e-5
    trial = pd.read_csv(ROOT / "transplant.csv").query(
        "field=='PDC' and arm=='direct' and episode in [3,10]"
    )
    assert (trial.usable == False).all() and set(trial.nleft) == {4, 6}
    paired = pd.read_csv(ROOT / "paired_arms.csv")
    assert len(paired) == 8 and (paired.nleft >= 8).all() and (paired.nright >= 8).all()
    for (q, field), g in paired.groupby(["quarter", "field"]):
        assert g.slope.nunique() == 1
        table = pd.read_csv(ROOT / "paired_stars.csv")
        panel = table[(table.quarter == q) & (table.field == field)]
        for r in g.itertuples():
            y = panel[panel.arm == r.arm]
            assert len(y) == r.n_stars
            assert np.isclose(
                y.masked_change.median(), r.inject_masked_p50, rtol=1.0e-8
            )
    print(
        "PASS fixed dates on unaltered KIC 2302548, two missing flanks and paired intervention"
    )


def inputs():
    f = pd.read_csv(ROOT / "downloads.csv")
    for row in f.itertuples():
        if row.status != "no_LC":
            assert (
                hashlib.sha256(path(row.kic, row.quarter).read_bytes()).hexdigest()
                == row.sha256
            )
    for q in range(9, 17):
        s = target_quarter(q)
        for w in s.weights.values():
            assert np.all(s.raw["good"][w.sum(axis=0) > 0])
            assert abs((SIGNS @ w) @ np.nan_to_num(s.raw["TIME"])) < 1.0e-7
            for lo, hi in blocks(w.sum(axis=0) > 0):
                assert s.guard[max(0, lo - 24) : hi + 24].all()
    print(
        "PASS local archive hashes, target absolute cadence support, linear cancellation and guards"
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--files", action="store_true")
    args = parser.parse_args()
    synthetic()
    data()
    intervention()
    if args.files:
        inputs()
