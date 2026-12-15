"""Estimate stellar color transfer from unrelated local single-star candidates."""

import gzip

import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord
from scipy.spatial import cKDTree

from forecast import ROOT


def local_table(name):
    p = ROOT.parent / "twins" / "data" / (name + ".tsv.gz")
    if not p.exists():
        raise FileNotFoundError(
            "Run ../twins/fetch.py to populate the GCNS cache first"
        )
    with gzip.open(p, "rt", encoding="utf-8") as f:
        header = next(line for line in f if line.strip() and not line.startswith("#"))
        next(f)
        next(f)
        return pd.read_csv(
            f,
            names=header.rstrip().split("\t"),
            sep="\t",
            skipinitialspace=True,
            comment="#",
            low_memory=False,
        )


def main():
    s = local_table("systems")
    q = local_table("stars")
    q["bp_rp"] = q.BPmag - q.RPmag
    q["MK"] = q.Ksmag + 5 * np.log10(q.Plx.clip(lower=0.0001)) - 10
    q["JK"] = q.Jmag - q.Ksmag
    known = pd.concat([s.SourceID1, s.SourceID2])
    good = (
        ~q.GaiaEDR3.isin(known)
        & (q.RUWE < 1.3)
        & (q.IPDfmp <= 1)
        & (q.WDprob < 0.1)
        & (q.GCNSprob > 0.9)
        & (q.Plx >= 10)
        & (q.Plx / q.e_Plx >= 20)
        & (q.RFBP > 25)
        & (q.RFRP > 25)
        & (q.RFG > 100)
        & q.bp_rp.between(1.3, 2.95)
        & q.MK.between(3.0, 7.8)
        & q.e_Ksmag.between(0.001, 0.045)
        & q.W1mag.between(8.0, 12.5)
        & q.W2mag.between(7.5, 12.5)
        & q.e_W1mag.between(0.001, 0.05)
        & q.e_W2mag.between(0.001, 0.05)
        & q.e_Jmag.between(0.001, 0.05)
    )
    q = q.loc[good].copy()
    q = q[abs(SkyCoord(q.RA_ICRS, q.DE_ICRS, unit="deg").galactic.b.deg) > 15]
    print("Eligible", len(q))
    stars = pd.read_csv(ROOT / "stars.csv", dtype={"source_id": str}).set_index("label")
    stars["JK"] = stars.j_m - stars.k_m
    results = []
    for features, scale, tag in [
        (["bp_rp", "MK"], [0.08, 0.35], "gaia"),
        (["bp_rp", "MK", "JK"], [0.08, 0.35, 0.06], "gaia_jk"),
    ]:
        tree = cKDTree(q[features].to_numpy() / scale)
        _, ix = tree.query(stars[features].to_numpy() / scale, k=250)
        for label, idx in zip(stars.index, ix):
            d = q.iloc[idx]
            for band in [1, 2]:
                c = d.Ksmag - d[f"W{band}mag"]
                result = {
                    "model": tag,
                    "label": label,
                    "band": band,
                    "n": len(idx),
                    "bp_rp": d.bp_rp.median(),
                    "MK": d.MK.median(),
                    "JK": d.JK.median(),
                    "median": c.median(),
                    "sigma": 1.4826 * np.median(abs(c - c.median())),
                    "p05": c.quantile(0.05),
                    "p95": c.quantile(0.95),
                }
                results.append(result)
    df = pd.DataFrame(results)
    df.to_csv(
        ROOT / "color_transfer.csv",
        index=False,
        float_format="%.9g",
        lineterminator="\n",
    )
    print(df.round(3).to_string(index=False))


if __name__ == "__main__":
    main()
