"""Propagate the original W2/W3 power-law prediction and paired scan scatter."""

import hashlib
import time

import numpy as np
import pandas as pd
import requests
from astropy.io import fits

from prepare import ROOT, SCRATCH

# Same calibrations and native magnitude convention as magnetic/physical.py.
VEGA = "https://ssb.stsci.edu/trds/calspec/alpha_lyr_stis_011.fits"
WISE = "https://irsa.ipac.caltech.edu/data/WISE/docs/release/All-Sky/expsup/figures/"
HASHES = [
    "60aebf5c193223f69061cd176d6309730c3210051fffad0dd6ad44475199ceaa",
    "6ade5b074dc7652e08c4de7767969126b7e48fdf4b6295bbf7f44e22d33ec1e9",
    "b0a86a7e86b07713cecfe9c853292d56f19da6c385de45f6265b676cc1330f2a",
    "8b22f32cc64d82aaf2fa3e7360cea220fc808c62823c5220b6c88b46c74bdb8b",
]


def resource(b):
    SCRATCH.mkdir(exist_ok=True)
    name = f"RSR-W{b}.txt" if b else "vega.fits"
    path = ROOT.parent / "infrared" / "data" / name
    if not path.exists():
        path = SCRATCH / name
        if not path.exists():
            time.sleep(6)
            q = requests.get(WISE + name if b else VEGA, timeout=90)
            q.raise_for_status()
            path.write_bytes(q.content)
    assert hashlib.sha256(path.read_bytes()).hexdigest() == HASHES[b]
    return path


def extrapolate(a2, a3):
    vega = fits.getdata(resource(0), 1)
    slopes = np.linspace(-6, 8, 7001)
    counts = []
    for b, f0 in enumerate([309540.0, 171787.0, 31674.0], 1):
        w, rsr = np.loadtxt(resource(b), usecols=(0, 1)).T
        ref = np.interp(w * 1e4, vega["WAVELENGTH"], vega["FLUX"])
        denominator = np.trapezoid(w * rsr * ref, w)
        vals = np.concatenate(
            [
                np.trapezoid((w / 4.6) ** (-aa[:, None]) * rsr / w, w, axis=1)
                for aa in np.array_split(slopes, 32)
            ]
        )
        counts.append(f0 * vals / denominator)
    c1, c2, c3 = counts
    # The W3/W2 ratio decreases monotonically across the relevant slopes.
    assert (np.diff(c3 / c2) < 0).all()

    def interp(y):
        return np.interp(a3 / a2, (c3 / c2)[::-1], y[::-1], left=np.nan, right=np.nan)

    return interp(slopes), a2 * interp(c1 / c2)


def weighted(x, sample, y, err):
    inv = 1 / err[sample]
    design = x[sample] * inv[:, :, None]
    return (np.linalg.pinv(design) @ (y[sample] * inv)[:, :, None])[:, :, 0]


def forecast(photometry=None):
    tab = pd.read_csv(ROOT.parent / "magnetic" / "scans_four.csv")
    v = tab.loc[tab.name == "LHS 1817"]
    w2, w3 = [v[v.band == b].set_index("scan_id").sort_index() for b in (2, 3)]
    use = w2.index.intersection(w3.index)
    w2, w3 = w2.loc[use], w3.loc[use]
    n = len(use)
    assert n == 12
    orb = ((w2.bjd.values + w3.bjd.values) * 0.5 - 2458357.72859) / 0.30992678
    x = np.column_stack([np.ones(n), np.cos(2 * np.pi * orb), np.sin(2 * np.pi * orb)])
    sample = np.random.default_rng(18172010).integers(n, size=(30000, n))
    # Retain identifiable three-parameter fits.
    sample = sample[np.linalg.matrix_rank(x[sample]) == 3]
    sample = np.vstack((np.arange(n), sample))
    coeff = [weighted(x, sample, t.y_mJy.values, t.e_mJy.values) for t in (w2, w3)]
    z2, z3 = [a[:, 1] + 1j * a[:, 2] for a in coeff]
    slope, pred = extrapolate(abs(z2), abs(z3))
    assert abs(pred[0] - 9.36176) < 0.002
    d = {
        "slope": slope,
        "nominal_W2_mJy": abs(z2),
        "nominal_W3_mJy": abs(z3),
        "forecast_W1_mJy": pred,
        "peak2_relative_cycles": np.angle(z2 / z2[0]) / (2 * np.pi),
    }
    if photometry is not None:
        w1 = photometry.set_index("scan_id").loc[use]
        a = weighted(x, sample, w1.flux.values, np.ones(n))
        coef = (a[:, 1] + 1j * a[:, 2]) / a[:, 0] * 198.53251
        proj = np.real(coef * np.conj(z2) / np.abs(z2))
        d.update(paired_W1_mJy=proj, forecast_minus_wing_mJy=pred - proj)
    result = []
    for name, u in d.items():
        data = u[1:]
        values = np.nanquantile(data, [0.025, 0.16, 0.5, 0.84, 0.975])
        result.append(
            dict(
                quantity=name,
                measured=u[0],
                draws=len(data),
                valid=np.isfinite(data).sum(),
                **dict(zip(("q025", "q16", "q50", "q84", "q975"), values)),
            )
        )
    return pd.DataFrame(result)


if __name__ == "__main__":
    d = pd.read_csv(ROOT / "target_scans.csv")
    r = forecast(
        d.loc[(d["run"] == "four") & (d["method"] == "primary") & (d.band == 1)]
    )
    r.to_csv(
        ROOT / "forecast.csv", index=False, float_format="%.8g", lineterminator="\n"
    )
    print(r.to_string(index=False))
