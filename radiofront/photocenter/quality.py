"""Check whether motion toward more positive V/I repeats on disjoint radio images."""

import numpy as np
import pandas as pd
from astropy.coordinates import get_body_barycentric
from astropy.time import Time

from reduce import HERE, select


def positions(g):
    t = Time(g.obs.to_numpy(), scale="utc")
    dt = (t.tdb.jyear - 2016)[:, None]
    earth = get_body_barycentric("earth", t, ephemeris="builtin").xyz.to_value("au").T
    ra, dec = np.deg2rad(g[["ra0", "dec0"]].to_numpy().T)
    radio_ra, radio_dec = np.deg2rad(g[["ra", "dec"]].to_numpy().T)
    east = np.column_stack([-np.sin(ra), np.cos(ra), np.zeros_like(ra)])
    north = np.column_stack(
        [-np.cos(ra) * np.sin(dec), -np.sin(ra) * np.sin(dec), np.cos(dec)]
    )
    tangent = np.stack([east, north], axis=1)
    radio = np.column_stack(
        [
            np.cos(radio_ra) * np.cos(radio_dec),
            np.sin(radio_ra) * np.cos(radio_dec),
            np.sin(radio_dec),
        ]
    )
    raw = np.rad2deg(np.einsum("ijk,ik->ij", tangent, radio)) * 3600
    parallax = g.parallax.to_numpy()[:, None] / 1000
    motion = dt * g[["pmra", "pmdec"]].to_numpy() / 1000
    corrected = raw - motion + parallax * np.einsum("ijk,ik->ij", tangent, earth)
    return corrected, raw


def order(g, field):
    v = g[field].to_numpy().reshape(-1, 2, 2)
    return (v[:, :, 1] > v[:, :, 0]).astype(int) - (v[:, :, 1] < v[:, :, 0]).astype(int)


def differences(x):
    return x[..., 1::2, :] - x[..., 0::2, :]


def run():
    data = pd.read_csv(HERE / "visits.csv.gz")
    coords = data[["ra", "dec"]].to_numpy()
    rounded = np.all(abs(10 * coords - np.rint(10 * coords)) < 1e-8, axis=1)
    g = select(data)
    shifted, raw = positions(g)
    x = shifted.reshape(-1, 4, 2)
    dx = differences(x)
    before = differences(raw.reshape(-1, 4, 2))
    fixed = np.all(before == 0, axis=(1, 2))
    assert rounded.all() and fixed.all()
    dot = np.prod(dx, axis=1).sum(axis=1)
    print(
        rounded.sum(),
        "coordinate pairs on 0.1-degree grid,",
        fixed.sum(),
        "fixed quartets",
    )
    print("spurious agreement after applying motion to rounded positions")
    for key in ("obs", "I"):
        print(key, np.sum(dot * order(g, key).prod(axis=1) > 0))
    print("polarization", np.sum(dot > 0))
    print(
        "largest apparent separation from Gaia", np.linalg.norm(shifted, axis=1).max()
    )
    g[["star", "row", "block", "obs", "ra", "dec", "ra0", "dec0"]].to_csv(
        HERE / "quantized.csv", index=False
    )


if __name__ == "__main__":
    run()
