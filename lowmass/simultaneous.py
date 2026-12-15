"""Check the Ks transfer with simultaneous D3 and D6 exposures of the same field."""

import csv
import json
import sys
import time

import numpy as np
import pandas as pd
import requests
from astropy import log
from astropy.io import fits
from astropy.time import Time
from astropy.wcs import WCS

from acquire import FOLDER, LIMIT, fetch, file_for
from extract import CAL, one, propagate
from forecast import ROOT, SCR, trend

log.setLevel("ERROR")


def choose():
    p = ROOT / "simultaneous_selection.csv"
    if p.exists():
        return pd.read_csv(p)
    v = pd.read_csv(ROOT / "selection.csv")
    refs = {}
    for rel in ["dr1", "qr3"]:
        with (SCR / f"spherex_{rel}.csv").open(encoding="utf-8") as f:
            for d in csv.DictReader(f):
                if d["energy_bandpassname"] == "SPHEREx-D3":
                    refs[(rel, d["obs_id"])] = d
    data = []
    for r in v.loc[v.det == 6].itertuples():
        if (r.release, r.obs_id) not in refs:
            continue
        row = refs[(r.release, r.obs_id)]
        with fits.open(file_for(r.key)) as h:
            hdr = h["IMAGE"].header
            t = Time(hdr["MJD-AVG"], format="mjd", scale="utc")
            pixels = WCS(hdr, h).celestial.all_world2pix(propagate(t)[:1], 0)
            wave = WCS(hdr, h, key="W").wcs_pix2world(pixels, 0)[0, 0]
        if 4.75 <= wave <= 4.98:
            data.append(
                {
                    "release": r.release,
                    "det": 3,
                    "mjd": float(row["t_min"]),
                    "obs_id": r.obs_id,
                    "url": row["access_url"],
                    "key": "d3_" + r.key,
                    "paired": r.key,
                    "wave6": wave,
                }
            )
    g = pd.DataFrame(data).sort_values("mjd")
    sub = []
    for _, q in g.groupby(np.digitize(g.mjd, [61000, 61200])):
        sub.append(
            q.iloc[np.rint(np.linspace(0, len(q) - 1, min(len(q), 12))).astype(int)]
        )
    out = pd.concat(sub).reset_index(drop=True)
    out.to_csv(p, index=False, float_format="%.12g")
    return out


def download(q):
    session = requests.Session()
    session.headers.update(
        {
            "User-Agent": "SETI-on-a-Shoestring/1.0 (IRSA differential stellar photometry)"
        }
    )
    for trial in range(3):
        for r in q.itertuples():
            if file_for(r.key).exists():
                continue
            if sum(p.stat().st_size for p in FOLDER.glob("*.fits")) + 6_000_000 > LIMIT:
                raise RuntimeError("Cutout budget reached")
            started = time.monotonic()
            try:
                fetch(session, r)
            except requests.RequestException as exc:
                print(r.key, type(exc).__name__, str(exc)[:155], flush=True)
                time.sleep(
                    120
                    if getattr(exc.response, "status_code", 0) in (403, 429, 503)
                    else 30
                )
            time.sleep(max(4.0, 25.5 - (time.monotonic() - started)))
    logs = [
        json.loads(file_for(row.key).with_suffix(".json").read_text())
        for row in q.itertuples()
    ]
    pd.DataFrame(logs).to_csv(ROOT / "simultaneous_inputs.csv", index=False)


def score(red, blue):
    x = red.merge(
        blue, on=["obs_id", "release"], suffixes=("_6", "_3"), validate="one_to_one"
    )
    assert abs(x.mjd_6 - x.mjd_3).max() < 2.0 / 86400.0
    x["pass_base"] = x.pair_wave_3.between(2.0, 2.4) & x.pair_wave_6.between(4.75, 4.98)
    for det in [3, 6]:
        x["pass_base"] &= x[f"pair_accepted_{det}"]
    for label in ["twin", "check"]:
        x["use_" + label] = x.pass_base.copy()
        for det in [3, 6]:
            x["use_" + label] &= x[f"{label}_accepted_{det}"] & (
                abs(x[f"pair_wave_{det}"] - x[f"{label}_wave_{det}"]) < 0.04
            )
        for col in ["total", "aperture"]:

            def ref(n, label=label, col=col):
                return (
                    x[f"{label}_{col}_{n}"]
                    * (x[f"{label}_wave_{n}"] / x[f"pair_wave_{n}"]) ** 2
                )

            x[label + "_" + col + "_extra"] = x[f"pair_{col}_6"] - x[
                f"pair_{col}_3"
            ] * ref(6) / ref(3)
            x[label + "_" + col + "_scale"] = x[f"pair_{col}_3"] / ref(3)
    x["cool"] = trend(x.pair_wave_6.to_numpy(), 301.7, CAL)
    x["warm"] = trend(x.pair_wave_6.to_numpy(), 346.4, CAL)
    fields = [
        "key_6",
        "key_3",
        "obs_id",
        "release",
        "mjd_6",
        "pair_wave_6",
        "pair_wave_3",
        "use_twin",
        "use_check",
        "cool",
        "warm",
    ]
    fields += [k for k in x if k.endswith(("_extra", "_scale"))]
    x[fields].to_csv(
        ROOT / "simultaneous.csv",
        index=False,
        float_format="%.10g",
        lineterminator="\n",
    )
    results = []
    for rel, g in x.groupby("release"):
        for label in ("twin", "check"):
            for mode in ("total", "aperture"):
                use = g.loc[g["use_" + label]]
                v = label + "_" + mode + "_extra"
                use = use[use[v].notna()]
                if len(use) == 0:
                    continue
                results.append(
                    {
                        "release": rel,
                        "control": label,
                        "method": mode,
                        "available": len(g),
                        "n": len(use),
                        "measured": use[v].median(),
                        "scatter": 1.4826 * (use[v] - use[v].median()).abs().median(),
                        "d3_ratio": use[label + "_" + mode + "_scale"].median(),
                        "forecast_cool": use.cool.median(),
                        "forecast_warm": use.warm.median(),
                        "residual_warm": (use[v] - use.warm).median(),
                        "above_warm": int((use[v] > use.warm).sum()),
                    }
                )
    df = pd.DataFrame(results)
    df.to_csv(
        ROOT / "simultaneous_summary.csv",
        index=False,
        float_format="%.10g",
        lineterminator="\n",
    )
    print(df.round(3).to_string(index=False), flush=True)


def main():
    if "--after-atlas" in sys.argv:
        while not (ROOT / "wise_inputs.csv").exists():
            time.sleep(60)
        time.sleep(27)
    q = choose()
    print(q.groupby("release").size(), flush=True)
    if "--plan" in sys.argv:
        return
    download(q)
    blue = pd.DataFrame([one(r) for r in q.itertuples()])
    blue.to_csv(
        ROOT / "d3_photometry.csv",
        index=False,
        float_format="%.11g",
        lineterminator="\n",
    )
    if not (ROOT / "photometry.csv").exists():
        from extract import main as extract

        extract()
    score(pd.read_csv(ROOT / "photometry.csv"), blue)


if __name__ == "__main__":
    main()
