import numpy as np
import pandas as pd
from bulk import REGIONS, ROOT
from catalog import load
from scan import write
from scipy.spatial import cKDTree


def spherical(ra, dec):
    a, d = np.deg2rad(ra), np.deg2rad(dec)
    return np.column_stack((np.cos(a) * np.cos(d), np.sin(a) * np.cos(d), np.sin(d)))


def neighbors(d):
    pos = spherical(d.ra, d.dec)
    targets = cKDTree(pos)
    rows = []
    for region in REGIONS:
        for x in load("GaiaSource", region):
            xyz = spherical(x.ra, x.dec)
            r, k = targets.query(xyz, distance_upper_bound=np.deg2rad(80 / 3600))
            yes = k < len(pos)
            q = x.loc[
                yes,
                [
                    "source_id",
                    "ra",
                    "dec",
                    "pmra",
                    "pmdec",
                    "phot_g_mean_mag",
                    "phot_rp_mean_mag",
                    "phot_variable_flag",
                    "phot_variable_best_class",
                ],
            ].copy()
            q["arcsec"] = np.rad2deg(2 * np.arcsin(r[yes] / 2)) * 3600
            q["target"] = d.source_id.to_numpy()[k[yes]]
            rows.append(q)
    return pd.concat(rows, ignore_index=True).sort_values(["target", "arcsec"])


if __name__ == "__main__":
    d = pd.read_csv(ROOT / "ranked.csv")
    p = neighbors(d)
    print(
        p[p.arcsec < 22][
            ["source_id", "target", "arcsec", "phot_g_mean_mag", "phot_variable_best_class"]
        ]
        .round(3)
        .to_string(index=False)
    )
    write(p, ROOT / "nearby.csv")
