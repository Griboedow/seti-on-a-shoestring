"""Recompute eclipse widths and rank tails with independent numerical checks."""

from math import comb
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.constants import c
from scipy.optimize import brentq

HERE = Path(__file__).resolve().parent


def exact_tail(size, k):
    # Number of four-way outcomes with sum at least k equals number with sum <= 3n-k.
    m = 3 * size - k
    return (
        sum(
            (-1) ** j * comb(size, j) * comb(m + size - 4 * j, size)
            for j in range(m // 4 + 1)
        )
        / 4**size
    )


def check():
    models = pd.read_csv(HERE / "elements.csv").set_index("star")
    geometry = pd.read_csv(HERE / "geometry.csv").set_index("star")
    matched = pd.read_csv(HERE / "matches.csv")
    scores = pd.read_csv(HERE / "results.csv").set_index(["star", "case", "high"])
    visits = pd.read_csv(HERE / "integrations.csv.gz")
    with np.load(HERE / "channels.npz") as f:
        raw = f["flux_sigma"]
    assert len(raw) == visits["count"].sum() == 82980
    for name, p in models.iterrows():
        g = geometry.loc[name]
        # Independent Kepler relation, using G M_sun in SI.
        a = (
            1.3271244e20 * (g.companion + g.pulsar) * (p.PB * 86400 / (2 * np.pi)) ** 2
        ) ** (1 / 3) / 1000
        np.testing.assert_allclose(a, g.separation_km, rtol=1e-7)
        assert (
            abs(a * (g.companion / (g.pulsar + g.companion)) * p.SINI * 1000 / c - p.A1)
            < 1e-5
        )

        def separation(offset, a=a, p=p):
            u = 2 * np.pi * offset
            return a * np.hypot(np.sin(u), np.cos(u) * np.sqrt(1 - p.SINI**2))

        width = brentq(lambda x, g=g: separation(x) - g.radius_km, 0, 0.24)
        assert abs(width - g.half_width) < 1e-8
    for key, part in matched.groupby(["star", "case", "high"]):
        star, _, high = key
        assert part.orbit.nunique() == len(part)
        width = geometry.loc[star].half_width
        ratios = []
        brighter = 0
        for _, quartet in part.groupby("group"):
            flux = []
            for row in quartet.itertuples():
                q = visits.loc[row.index]
                assert q.star == star and q.high == high
                layer = raw[q.start : q.start + q["count"]]
                ok = np.all(np.isfinite(layer), axis=1) & (layer[:, 1] > 0)
                flux.append(np.median(layer[ok, 0]))
                np.testing.assert_allclose(flux[-1], row.median_mjy)
                if row.role == "target":
                    t = (
                        np.linspace(-0.5, 0.5, 10001)
                        * q.duration
                        / (86400 * models.loc[star].PB)
                    )
                    fraction = (np.abs(row.offset + t) < width).mean()
                    assert fraction >= 0.7998 and abs(fraction - row.overlap) < 0.0002
                else:
                    assert abs(row.offset) >= 3 * width
            assert len(flux) == 4
            ratios.append(flux[0] / np.median(flux[1:]))
            brighter += sum(x > flux[0] for x in flux[1:])
        report = scores.loc[key]
        np.testing.assert_allclose(
            [np.median(ratios), exact_tail(len(ratios), brighter)],
            [report.ratio, report.p],
        )
    assert scores.band_pass.sum() == 0
    assert list(
        pd.read_csv(HERE / "recovery.csv").groupby(["loss_low", "loss_high"]).both.sum()
    ) == [0, 20, 384, 0, 512]
    print("Verified 4 projected orbits and all observed comparisons.")


if __name__ == "__main__":
    check()
