"""Co-observed NEOWISE apertures over the unresolved pair and the two comparisons."""

import hashlib
import json
import sys
import time

import numpy as np
import pandas as pd
import requests
from astropy.time import Time

from forecast import DEC, ROOT, SCR

S = pd.read_csv(ROOT / "stars.csv", dtype={"source_id": str}).set_index("label")
K = 10 ** (-0.4 * S.k_m)
EPOCH = Time("2021-02-25", scale="utc").mjd
BANDS = (1, 2)
FIELDS = ("target", "twin", "check")


def retrieve():
    fields = [
        "ra",
        "dec",
        "scan_id",
        "frame_num",
        "mjd",
        "qual_frame",
        "cc_flags",
        "moon_masked",
        "sso_flg",
    ]
    fields.extend(
        f"w{band}{name}_{index}"
        for band in BANDS
        for name in ("mag", "sigm", "flg")
        for index in (3, 4)
    )
    records = []
    sources = []
    last = 0.0
    for label in FIELDS:
        star = S.loc[label]
        p = SCR / ("neowise_" + label + ".csv")
        q = (
            "SELECT "
            + ",".join(fields)
            + f" FROM neowiser_p1bs_psd WHERE CONTAINS(POINT(ra,dec),CIRCLE({star.ra:.9f},{star.dec:.9f},0.0011))=1"
        )
        url = "https://irsa.ipac.caltech.edu/TAP/sync"
        params = {
            "QUERY": q,
            "LANG": "ADQL",
            "FORMAT": "csv",
            "REQUEST": "doQuery",
            "MAXREC": 10000,
        }
        if not p.exists():
            time.sleep(max(0.1, 25.5 - (time.monotonic() - last)))
            last = time.monotonic()
            resp = requests.get(url, params=params, timeout=(15, 300))
            resp.raise_for_status()
            assert resp.content.startswith(b"ra,") and len(resp.content) < 3_000_000
            p.write_bytes(resp.content)
        t = pd.read_csv(p, dtype={"cc_flags": str, "moon_masked": str, "scan_id": str})
        assert len(t) < 10000
        records.append(t)
        sources.append(
            {
                "name": label,
                "url": requests.Request("GET", url, params=params).prepare().url,
                "bytes": p.stat().st_size,
                "sha256": hashlib.sha256(p.read_bytes()).hexdigest(),
            }
        )
        print(label, len(t), flush=True)
    (ROOT / "history_source.json").write_text(json.dumps(sources, indent=2))
    return pd.concat(records, ignore_index=True)


def match(t):
    stars = []
    for label in FIELDS:
        s = S.loc[label]
        r = np.hypot((t.ra - s.ra) * np.cos(np.deg2rad(DEC)), t.dec - s.dec) * 3600
        y = (
            t.assign(sep=r, label=label)
            .loc[r <= 3.0]
            .sort_values("sep")
            .drop_duplicates(["scan_id", "frame_num"])
        )
        stars.append(y)
    d = pd.concat(stars, ignore_index=True).sort_values("mjd")
    d["visit"] = (d.mjd.diff() > 30).cumsum()
    d["frame"] = d.scan_id + "_" + d.frame_num.astype(str)
    d["ok"] = (
        (d.qual_frame >= 5)
        & (d.sso_flg == 0)
        & d.cc_flags.str.startswith("00")
        & d.moon_masked.str.startswith("00")
    )
    return d


def calculate(d):
    records = []
    for band in BANDS:
        for index in (3, 4):
            suffix = f"w{band}mag_{index}"
            ok = d.ok & d[f"w{band}sigm_{index}"].notna() & d[suffix].notna()
            # This second pass is an explicit relaxation after seeing attrition.
            for rule, flags in [
                ("strict", [0, 1]),
                ("bad_pixel_allowed", [0, 1, 2, 3]),
            ]:
                good = ok & d[f"w{band}flg_{index}"].isin(flags)
                x = d.assign(eligible=good)
                for visit, v in x.groupby("visit"):
                    target = v[v.label == "target"]
                    a = (
                        v[v.eligible]
                        .pivot(index="frame", columns="label", values=suffix)
                        .reindex(columns=list(FIELDS))
                    )
                    for label in ("twin", "check"):
                        pair = a[["target", label]].dropna()
                        extra = (
                            10 ** (0.4 * (pair[label] - pair.target))
                            * K[label]
                            / (K.target + K.neighbor)
                            - 1
                        )
                        matched = target[target.frame.isin(pair.index)]
                        mid = v.mjd.median()
                        records.append(
                            {
                                "rule": rule,
                                "band": band,
                                "radius_arcsec": 2.75 * (index + 1),
                                "reference": label,
                                "visit": visit,
                                "mjd": mid,
                                "date": Time(mid, format="mjd").iso[:10],
                                "start_mjd": matched.mjd.min(),
                                "end_mjd": matched.mjd.max(),
                                "nearest_dip_days": np.abs(matched.mjd - EPOCH).min(),
                                "target_dip_days": np.abs(target.mjd - EPOCH).min(),
                                "n_target": len(target),
                                "target_good": target.eligible.sum(),
                                "reference_good": sum(v.eligible & (v.label == label)),
                                "n": len(extra),
                                "qualifies": len(extra) >= 4,
                                "excess": extra.median(),
                                "scatter": 1.4826
                                * (extra - extra.median()).abs().median(),
                            }
                        )
    return pd.DataFrame(records)


def main():
    if "--after-D3" in sys.argv:
        while not (ROOT / "simultaneous_inputs.csv").exists():
            time.sleep(60)
        time.sleep(27)
    q = match(retrieve())
    print(q.groupby("label").ok.agg(["size", "sum"]), flush=True)
    v = calculate(q)
    v.to_csv(
        ROOT / "history.csv", index=False, float_format="%.10g", lineterminator="\n"
    )
    print(
        v[v.qualifies]
        .groupby(["rule", "band", "radius_arcsec", "reference"])
        .excess.agg(["size", "min", "median", "max"])
        .round(4)
    )
    print(
        v[
            (v.band == 2)
            & (v.radius_arcsec == 13.75)
            & (v.reference == "twin")
            & v.qualifies
        ]
        .round(4)
        .to_string(index=False)
    )


if __name__ == "__main__":
    main()
