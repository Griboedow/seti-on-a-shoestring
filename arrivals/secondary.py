"""Separate PSF-catalog sanity check for targets lacking DR24 light-curve coverage."""
import json
from types import SimpleNamespace

import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

from frames import COLS, STORE, frame, frozen, objects, scene
from geometry import CACHE, ROOT, irsa, xyz
from ground import combine, individual, mjd


def other_nights(row):
    where = (f"field={row.field} and ccdid={row.ccdid} and qid={row.qid} "
             f"and filtercode='{row.filtercode}' and exptime=30 and infobits<33554432 "
             f"and obsjd between {row.obsjd-365:.7f} and {row.obsjd+365:.7f}")
    table = irsa(f"dates{row.name}.tbl", COLS, where)
    table["dt"] = table.obsjd - row.obsjd
    table = table[table.dt.abs().between(1., 365., inclusive="right")].copy()
    table["night"] = np.floor(table.obsjd - 7/24)
    table = table.sort_values("dt", key=abs).drop_duplicates("night")
    return pd.concat([table[table.dt < 0].head(12), table[table.dt > 0].head(12)])


def association(row, tic):
    """Resolve the nearest static-reference displacement along and across proper motion."""
    event = scene(row).iloc[0]
    ref = objects(row)
    ra = 3600*((event.ra-ref.ra+180) % 360 - 180)*np.cos(np.radians(event.dec))
    dec = 3600*(event.dec-ref.dec)
    sep = np.hypot(ra, dec)
    oid = sep.idxmin()
    u, v = tic.pmRA/1000, tic.pmDEC/1000
    pm = np.hypot(u, v)
    return dict(flags=int(event["flags"]), nearest_oid=oid, ref_offset_arcsec=sep[oid],
                pm_arcsec_yr=pm, equivalent_yr=(ra[oid]*u + dec[oid]*v)/pm**2,
                across_arcsec=(ra[oid]*v - dec[oid]*u)/pm)


def remeasure(row, tic):
    first = scene(row)
    event = first[(first["flags"] == 0) & (first.sep <= 180)].reset_index(drop=True)
    if not len(event) or event.iloc[0].sep > 1.5 or (event.sep < 3).sum() != 1:
        return {"status": "no unique unflagged event"}
    event = event[(event.sep <= 1.5) | (event.sep >= 6)].reset_index(drop=True)
    dates = other_nights(row)
    dates.to_csv(STORE / f"chosen{row.name}.csv", index=False)
    mag = np.full((len(dates), len(event)), np.nan)
    for k, exp in enumerate(dates.itertuples()):
        p = STORE / f"comparison{exp.expid}-{exp.ccdid}-{exp.qid}.fits"
        image = frame(exp, p)
        img = image[image["flags"] == 0]
        tree = cKDTree(xyz(img.ra, img.dec))
        ra, dec = event.ra.to_numpy(copy=True), event.dec.to_numpy(copy=True)
        years = exp.dt / 365.25
        ra[0] = row.RA + years * tic.pmRA / (3.6e6 * np.cos(np.radians(row.Dec)))
        dec[0] = row.Dec + years * tic.pmDEC / 3.6e6
        dist, ix = tree.query(xyz(ra, dec), k=2)
        good = (dist[:, 0]*206264.806 <= 1.5) & (dist[:, 1]*206264.806 >= 3)
        mag[k, good] = img.mag.to_numpy()[ix[good, 0]]
    comparison = []
    primary = None
    for i, star in enumerate(event.itertuples()):
        use = np.isfinite(mag[:, i])
        visits = pd.DataFrame(dict(mjd=dates.obsjd.to_numpy()[use] - 2400000.5 + 15/86400,
                                   mag=mag[use, i]))
        detection = SimpleNamespace(oid=star.sourceid, mag=star.mag,
                                    magerr=star.sigmag, sep=star.sep)
        result = individual(visits, detection, mjd(row))
        if i == 0:
            if result is None:
                return {"status": "short baseline", "n": int(use.sum())}
            primary = result
            primary["sourceid"] = primary.pop("oid")
        elif result is not None and max(result["quoted"], result["scatter"]) <= .03:
            comparison.append(result)
            if len(comparison) == 8:
                break
    return combine(primary, comparison)[0]


def main():
    rows = frozen()
    missing = pd.read_csv(ROOT / "ground.csv").query("status != 'covered'")
    if not list(CACHE.glob("tc_*.json")):
        raise RuntimeError("Run geometry.py first for TIC proper motions.")
    tic = pd.DataFrame([item for p in CACHE.glob("tc_*.json")
                        for item in json.loads(p.read_bytes())["data"]]).set_index("ID")
    estimates = []
    for node in missing.node:
        r = rows.loc[node]
        print("Checking", node, r.TICID, flush=True)
        result = remeasure(r, tic.loc[r.TICID])
        estimates.append(dict(node=node, **association(r, tic.loc[r.TICID]), **result))
        print(result, flush=True)
    pd.DataFrame(estimates).to_csv(ROOT / "secondary.csv", index=False,
                                   float_format="%.8g", lineterminator="\n")


if __name__ == "__main__":
    main()
