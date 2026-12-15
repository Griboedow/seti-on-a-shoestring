"""Retrieve additional M-star temperature points for an exploratory cool-spot bound."""

import numpy as np
import pandas as pd
from astropy.io import fits

from passbands import photons
from retrieve import PHX, ROOT, SCR, get, name_at

SPOTS = (2600, 2800, 3000)

if __name__ == "__main__":
    rows = []
    for t in SPOTS:
        name = name_at(t, 5.0)
        rows.append(get(name, PHX + name, signature=b"SIMPLE"))
    pd.DataFrame(rows).to_csv(
        ROOT / "cool_models.csv", index=False, lineterminator="\n"
    )

    # Project the PHOENIX angular response onto a linear limb law for the
    # W2/W3 comparison. These rounded values are used in colour.py.
    checks = []
    for temp, target in zip((*SPOTS, 3200), (0.237, 0.195, 0.167, 0.151), strict=True):
        with fits.open(SCR / name_at(temp, 5.0), memmap=False) as ff:
            h = ff[0].header
            x = (h["CRVAL1"] + np.arange(h["NAXIS1"]) * h["CDELT1"]) / 10.0
            mu = ff[1].data.astype(float)
            counts = photons("W2", x, ff[0].data.astype(float))
            grid = np.linspace(0.01, 1.0, 2000)
            ratio = np.interp(grid, mu, counts) / counts[-1]
            u = np.sum(grid * (1.0 - ratio) * (1.0 - grid)) / np.sum(
                grid * (1.0 - grid) ** 2
            )
            assert round(u, 3) == target
            checks.append({"temp": temp, "linear_u": u, "rounded": target})
    pd.DataFrame(checks).to_csv(
        ROOT / "limb.csv", index=False, float_format="%.11g", lineterminator="\n"
    )
