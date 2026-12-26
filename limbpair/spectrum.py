"""Estimate the relative visit vector from the short wavelengths only."""
import io

import numpy as np
import pandas as pd

from fit import HERE, VISITS, archive


TEAMS = ["Espinoza", "Canas", "Grant", "Gressier", "Long", "Stevenson"]
MODES = ["reciprocal", "depth", "fixed"]
REF = 4800.


def spectra(z, team, mode, long):
    frames = []
    for v in VISITS:
        path = ("TRAPPIST-1e-GTO-2025-main/espinoza+2025/figure2/spectra/"
                f"JWST_PRISM_{team}{v}.txt")
        arr = np.loadtxt(io.BytesIO(z.read(path)), usecols=[0, 3, 4])
        take = (arr[:, 0] >= 1.) & (arr[:, 0] <= 5.1) & ((arr[:, 0] >= 2.5) == long)
        frames.append(pd.DataFrame(arr[take], columns=["wave", f"d{v}", f"s{v}"]).set_index("wave"))
    table = pd.concat(frames, axis=1, join="inner").sort_index()
    ok = np.isfinite(table).all(axis=1) & (table > 0).all(axis=1)
    d = table.loc[ok, [f"d{v}" for v in VISITS]].to_numpy()
    s = table.loc[ok, [f"s{v}" for v in VISITS]].to_numpy()
    assert len(d) >= 10 and table.index.is_unique
    y = d if mode == "depth" else REF**2/d
    sigma = s*(REF/d)**2 if mode == "reciprocal" else s
    return table.index.to_numpy()[ok], y, sigma


def direction(y, sigma):
    scale = np.sqrt(np.mean(sigma**2, axis=-1, keepdims=True))
    samples = (y-y.mean(axis=-1, keepdims=True))/scale
    _, singular, vec = np.linalg.svd(samples, full_matrices=False)
    first = vec[..., 0, :]
    pivot = np.argmax(abs(first), axis=-1, keepdims=True)
    flipped = np.sign(np.take_along_axis(first, pivot, axis=-1))
    return first*flipped, singular[..., 0]**2/(singular**2).sum(axis=-1)


def predictions(z):
    rows = []
    for team in TEAMS:
        for mode in MODES:
            w, y, err = spectra(z, team, mode, False)
            vec, fraction = direction(y, err)
            rows.append(dict(team=team, mode=mode, n=len(w), fraction=fraction,
                             **dict(zip(["v"+n for n in VISITS], vec))))
    return pd.DataFrame(rows)


if __name__ == "__main__":
    with archive() as z:
        result = predictions(z)
    result.to_csv(HERE/"direction.csv", index=False, float_format="%.13g")
    print(result.loc[result["mode"] == MODES[0]].round(4).to_string(index=False))
