"""Retrieve only published RV tables, then validate the frozen velocity signs.

Raw papers and service responses stay in the ignored scratch/ directory.
No spectra, spectral-line outputs or fitted search velocities are inputs.
Run from ellipses/ with Poppler's pdftotext on PATH.
"""

import re
import subprocess
from dataclasses import replace
from hashlib import sha256
from pathlib import Path

import numpy as np
import pandas as pd
import requests
from astropy.time import Time

from velocity import DAY_S, GJ, K2, K2_ALT, TAU, relative, stellar_shape

CACHE = Path("scratch")
CACHE.mkdir(exist_ok=True)
VIZIER = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv"


def download(name, url, params=None):
    target = CACHE / name
    if not target.is_file():
        reply = requests.get(url, params=params, timeout=60)
        reply.raise_for_status()
        if name.endswith(".pdf") and not reply.content.startswith(b"%PDF"):
            raise ValueError(f"{name} is not a PDF")
        if name.endswith(".tsv") and "#Table" not in reply.text:
            raise ValueError(f"{name} is not a VizieR table")
        target.write_bytes(reply.content)
    return target


def paper(key, arxiv):
    path = download(key + ".pdf", "https://arxiv.org/pdf/" + arxiv)
    return (
        subprocess.check_output(
            ["pdftotext", "-layout", "-enc", "UTF-8", str(path), "-"],
        )
        .decode("utf-8")
        .replace("\r", "")
        .replace("−", "-")
    )


def vizier(key, source, columns, **extra):
    path = download(
        key + ".tsv",
        VIZIER,
        {"-source": source, "-out": columns, "-out.max": 800, **extra},
    )
    lines = path.read_text(encoding="utf-8").splitlines()
    fields = columns.split(",")
    pos = lines.index("\t".join(fields))
    return [
        line.split()
        for line in lines[pos + 3 :]
        if line.strip() and not line.startswith("#")
    ]


def tables():
    # TT and TDB differ by milliseconds, but apply the actual conversion.
    text = paper("l14", "1409.4038")
    tt, rv, err = np.array(
        re.findall(r"(?m)^[ \t]*(\d{4}\.\d{5})\s+(9\.\d{6})\s+(0\.\d{6})[ \t]*$", text),
        float,
    ).T
    t = Time(tt + 2450000, format="jd", scale="tt").tdb.jd
    yield "GJ 436 b", "HARPS", 171, t, rv * 1000, err * 1000, np.zeros(len(t))

    values = vizier(
        "r21v", "J/ApJS/255/8/table6", "CPS,Inst,BJD,RVel,e_RVel", CPS="hip57087"
    )
    assert {row[0] for row in values} == {"hip57087"}
    t, rv, err = np.array([row[2:] for row in values], float).T
    instrument = np.array([row[1] for row in values])
    assert set(instrument) == {"j", "k"}
    yield "GJ 436 b", "HIRES", 345, t, rv, err, instrument

    values = vizier("c19", "J/A+A/621/A49", "Time,RV,e_RV")
    t, rv, err = np.array(values, float).T
    t += 2450000
    # The fiber upgrade lies in a gap between 2457148 and 2457199.
    yield "K2-18 b", "HARPS", 106, t, rv, err, t >= 2457173.5

    text = paper("s18", "1805.00830").split("Table 6. Radial Velocities")[-1]
    t, rv, err = np.array(
        re.findall(r"(?m)^[ \t]*(\d{4}\.\d{6})\s+([-\d.]+)\s+([\d.]+)\s", text), float
    ).T
    yield "K2-18 b", "CARMENES", 58, t + 2450000, rv, err, np.zeros(len(t))


def describe(planet, instrument, t, rv, err, group, orbit, label):
    # The instrument columns absorb offsets, with no free phase for planet b.
    columns = [(group == x).astype(float) for x in np.unique(group)]
    if planet == "K2-18 b":
        ang = TAU * (t - 2457263.69) / 8.997
        columns += [np.cos(ang), np.sin(ang)]
    x = np.column_stack(columns)
    y = rv
    rootw = 1 / np.hypot(err, 2.0)

    def fitted(matrix, data):
        mat = rootw[:, None] * matrix
        beta = np.linalg.lstsq(mat, rootw * data, rcond=None)[0]
        resid = data - matrix @ beta
        return beta, resid

    def wrms(resid):
        return np.sqrt(np.average(resid**2, weights=rootw**2))

    def fixed_rms(o, sign=1):
        signal = sign * o.kstar * stellar_shape(o, t)
        return wrms(fitted(x, y - signal)[1])

    # The fitted sign is the diagnostic. Use a day-clustered sandwich SE
    # for repeat observations, not a significance for an orbit discovery.
    X = np.column_stack([x, stellar_shape(orbit, t)])
    b, r = fitted(X, y)
    days = np.unique(np.floor(t))
    score = X * (r * rootw**2)[:, None]
    u = np.array([score[np.floor(t) == day].sum(axis=0) for day in days])
    bread = np.linalg.inv(X.T @ (X * (rootw**2)[:, None]))
    scale = len(days) / (len(days) - 1) * (len(y) - 1) / (len(y) - X.shape[1])
    cov = scale * bread @ (u.T @ u) @ bread
    return {
        "planet": planet,
        "instrument": instrument,
        "shape": label,
        "n": len(y),
        "nights": len(days),
        "first_bjd": t.min(),
        "last_bjd": t.max(),
        "K_fit_ms": b[-1],
        "K_cluster_se_ms": np.sqrt(cov[-1, -1]),
        "K_ref_ms": orbit.kstar,
        "wrms_free_ms": wrms(r),
        "wrms_fixed_ms": fixed_rms(orbit),
        "wrms_sign_flipped_ms": fixed_rms(orbit, -1),
        "wrms_omega_plus180_ms": fixed_rms(replace(orbit, omega=orbit.omega + 180)),
        "wrms_no_b_ms": wrms(fitted(x, y)[1]),
    }


def main():
    rows, provenance, matches = [], [], []
    tracks = pd.read_csv("tracks.csv")
    for planet, instrument, n, t, rv, err, group in tables():
        assert n == len(t) == len(np.unique(t)) and np.all(err > 0)
        data = "\n".join(f"{a:.7f},{b:.6f},{c:.6f}" for a, b, c in zip(t, rv, err))
        provenance.append(
            {
                "planet": planet,
                "instrument": instrument,
                "n": n,
                "sha256_bjd_rv_error": sha256(data.encode("ascii")).hexdigest(),
            }
        )
        o = GJ if planet == "GJ 436 b" else K2
        if instrument == "HARPS":
            mid = tracks.loc[
                tracks.hostname == planet[:-2], "bjd_mid_tdb_approx"
            ].to_numpy()
            idx = np.argmin(abs(t[:, None] - mid[None, :]), axis=0)
            delta = (t[idx] - mid) * DAY_S
            valid = abs(delta) < 300
            assert np.unique(idx[valid]).size == valid.sum()
            diff = relative(o, t[idx[valid]]) - relative(o, mid[valid])
            matches.append(
                {
                    "planet": planet,
                    "n_selected": len(mid),
                    "n_nearest_within_300s": valid.sum(),
                    "median_published_minus_calc_s": np.median(delta[valid]),
                    "median_abs_s": np.median(abs(delta[valid])),
                    "p95_abs_s": np.quantile(abs(delta[valid]), 0.95),
                    "max_abs_s": np.max(abs(delta[valid])),
                    "max_abs_kms": np.max(abs(diff)),
                }
            )
        for model, label in [(o, "primary"), (replace(o, ecc=0), "circular")]:
            rows.append(describe(planet, instrument, t, rv, err, group, model, label))
        if planet == "K2-18 b":
            rows.append(
                describe(planet, instrument, t, rv, err, group, K2_ALT, "sarkis")
            )
    pd.DataFrame(matches).to_csv("clock_check.csv", index=False, float_format="%.6f")
    results = pd.DataFrame(rows)
    print(results.round(3).to_string(index=False))
    results.to_csv("rv_check.csv", index=False, float_format="%.6f")
    pd.DataFrame(provenance).to_csv("rv_sources.csv", index=False)
    assert (results.loc[results["shape"] == "primary", "K_fit_ms"] > 0).all()


if __name__ == "__main__":
    main()
