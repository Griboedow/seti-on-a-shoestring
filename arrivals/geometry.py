"""List four-way geometric opportunities from pointing metadata. No light curves."""
import json
from pathlib import Path
from time import sleep

import numpy as np
import pandas as pd
import requests
from astropy.coordinates import EarthLocation, SkyCoord, get_body_barycentric
from astropy.time import Time
from astropy.utils import iers
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.spatial import cKDTree


ROOT = Path(__file__).resolve().parent
CACHE = ROOT / "scratch"
IBE = "https://irsa.ipac.caltech.edu/ibe/search/ztf/products/sci"
FIELDS = ("https://raw.githubusercontent.com/MickaelRigault/ztfquery/"
          "401c2805008e70e2aa8fd608d1b07f6fa0d535e6/ztfquery/data/ztf_fields.txt")
PALOMAR = EarthLocation.from_geodetic(-116.859, 33.357, 1700)
iers.conf.auto_download = False


def archive(name, url, **kwargs):
    p = CACHE / name
    if not p.exists():
        CACHE.mkdir(exist_ok=True)
        req = requests.post if "data" in kwargs else requests.get
        r = req(url, timeout=(15, 150), **kwargs)
        r.raise_for_status()
        if name.endswith(".json") and r.json()["status"] != "COMPLETE":
            raise RuntimeError("Incomplete TIC query")
        if name.endswith(".tbl") and b"QUERY_STATUS = 'OK'" not in r.content[:500]:
            raise RuntimeError("Incomplete IRSA query")
        p.write_bytes(r.content)
        sleep(2)
    return p


def irsa(name, cols, where):
    p = archive(name, IBE, params={"COLUMNS": cols, "WHERE": where})
    with p.open() as f:
        n = next(i for i, line in enumerate(f) if not line.startswith(("\\", "|")))
    return pd.read_csv(p, sep=r"\s+", skiprows=n, names=cols.split(","))


def xyz(ra, dec):
    a, d = np.radians(np.asarray(ra)), np.radians(np.asarray(dec))
    return np.stack((np.cos(a) * np.cos(d), np.sin(a) * np.cos(d), np.sin(d)), axis=-1)


def opportunities(sec, exposures, fields):
    # One day inside each nominal boundary, limited by the IRSA date query.
    lo, hi = {56: (2459824.5, 2459851.5), 57: (2459853.5, 2459879.5)}[sec]
    z = exposures[exposures.obsjd.between(lo, hi) & exposures.exptime.eq(30)
                  & exposures.filtercode.isin(["zg", "zr"])].sort_values("obsjd")
    target_file = archive(f"target{sec}.csv",
                          f"https://tess.mit.edu/public/target_lists/2m/all_targets_S0{sec}_v1.csv")
    t = pd.read_csv(target_file, comment="#").drop_duplicates("TICID")
    t = t[t.Tmag.between(12, 14.5)]
    u = xyz(t.RA, t.Dec)
    fp = fields.loc[z.field.unique()]
    near = cKDTree(u).query_ball_point(xyz(fp.RA, fp.Dec), 2 * np.sin(np.deg2rad(3.5) / 2))
    by_field = dict(zip(fp.index, near))
    ie, it = np.array([(i, j) for i, field in enumerate(z.field) for j in by_field[field]]).T
    obs = z.iloc[ie].reset_index(drop=True)
    b = pd.concat([t.iloc[it].reset_index(drop=True), obs], axis=1)
    b["sector"] = sec
    # Preserve the preliminary geocentric cut, then calculate exact site BJD below.
    tm = Time(z.obsjd.to_numpy(), format="jd", scale="utc")
    earth = get_body_barycentric("earth", tm).xyz.to_value("au").T
    b["proxy"] = (b.obsjd - 2459800) * 86400 + 15 + 499.0048 * np.sum(earth[ie] * u[it], axis=1)
    b = b.sort_values("proxy").reset_index(drop=True)
    times, oj, cam = (b[key].to_numpy() for key in ["proxy", "obsjd", "Camera"])
    ij = cKDTree(times[:, None]).query_pairs(30, output_type="ndarray")
    i, j = ij.T
    good = (abs(cam[i] - cam[j]) >= 2) & (abs(oj[i] - oj[j]) * 86400 >= 240)
    return b, ij[good]


def catalog(ids):
    rows = []
    for j in range(0, len(ids), 200):
        tic = ids[j:j+200]
        query = {"service": "Mast.Catalogs.Filtered.Tic", "format": "json",
                 "params": {"columns": "ID,d,Tmag,GAIA,plx,e_plx",
                            "filters": [{"paramName": "ID", "values": list(map(str, tic))}]},
                 "pagesize": 500, "page": 1}
        p = archive(f"tc_{j}.json", "https://mast.stsci.edu/api/v0/invoke",
                    data={"request": json.dumps(query)})
        batch = json.loads(p.read_bytes())["data"]
        if {int(a["ID"]) for a in batch} != set(tic):
            raise ValueError(f"TIC batch {j} changed")
        rows.extend(batch)
    return pd.DataFrame(rows).set_index("ID")


def margins(b):
    """Signed distance to the nearest side of the best exposed spherical polygon."""
    ids = sorted(b.expid.unique())
    batches = []
    for j in range(0, len(ids), 120):
        sql = ",".join(map(str, ids[j:j+120]))
        batches.append(irsa(f"geo_quadrants{j}.tbl",
                            "expid,ccdid,qid,ra1,dec1,ra2,dec2,ra3,dec3,ra4,dec4",
                            f"expid in ({sql}) and infobits<33554432"))
    q = pd.concat(batches, ignore_index=True)
    assert set(q.expid) == set(ids)
    vv = xyz(q[["ra1", "ra2", "ra3", "ra4"]], q[["dec1", "dec2", "dec3", "dec4"]])
    nn = np.cross(vv, np.roll(vv, 1, axis=1))
    nn /= np.linalg.norm(nn, axis=2, keepdims=True)
    nn *= np.sign(np.einsum("ijk,ik->ij", nn, vv.mean(axis=1)))[:, :, None]
    sky = xyz(b.RA, b.Dec)
    edge = np.zeros(len(b))
    best = np.zeros(len(b), dtype=int)
    for eid, ii in b.groupby("expid").indices.items():
        jj = np.where(q.expid.to_numpy() == eid)[0]
        distance = np.einsum("ijk,lk->ilj", nn[jj], sky[ii]).min(axis=2)
        edge[ii] = np.degrees(np.arcsin(distance.max(axis=0))) * 3600
        best[ii] = jj[distance.argmax(axis=0)]
    b["edge_arcsec"] = edge
    b[["ccdid", "qid"]] = q.iloc[best][["ccdid", "qid"]].values


def build():
    z = irsa("ztf_info.tbl", "obsjd,expid,ccdid,qid,field,filtercode,exptime",
             "obsjd between 2459818.5 and 2459879.5 and ccdid=8 and qid=1 and infobits<33554432")
    assert z.expid.is_unique
    fields = pd.read_csv(archive("fields.txt", FIELDS)).set_index("ID")
    a, ij1 = opportunities(56, z, fields)
    b, ij2 = opportunities(57, z, fields)
    ij = np.concatenate((ij1, ij2 + len(a)))
    b = pd.concat((a, b), ignore_index=True)
    tc = catalog(sorted(b.iloc[np.unique(ij)].TICID.unique()))
    b["pc"] = b.TICID.map(tc.d)
    ok = b.TICID.isin(tc.index[tc.objType == "STAR"]) & (b.pc > 0) & (b.pc < 100)
    ok &= ~b.obsjd.between(2459863.25, 2459866.45)
    ij = ij[ok.to_numpy()[ij].all(axis=1)]
    keep, ij = np.unique(ij, return_inverse=True)
    b = b.iloc[keep].reset_index(drop=True)
    margins(b)
    mid = Time(b.obsjd.to_numpy() + 15 / 86400, format="jd", scale="utc", location=PALOMAR)
    targets = SkyCoord(b.RA.to_numpy(), b.Dec.to_numpy(), unit="deg")
    b["btjd"] = (mid.tdb + mid.light_travel_time(targets)).jd - 2457000
    ij = ij[(b.edge_arcsec.to_numpy()[ij] > 20).all(axis=1)]
    ij = ij[np.abs(np.diff(b.btjd.to_numpy()[ij], axis=1)[:, 0]) * 86400 <= 30]
    keep, ij = np.unique(ij, return_inverse=True)
    b = b.iloc[keep].reset_index(drop=True)
    # Stable node IDs independent of query response order.
    order = b.sort_values(["sector", "expid", "TICID"]).index.to_numpy()
    b = b.iloc[order].reset_index(drop=True)
    pairs = pd.DataFrame(np.sort(np.argsort(order)[ij], axis=1), columns=["a", "b"])
    pairs = pairs.sort_values(["a", "b"]).reset_index(drop=True)
    b = b[["sector", "TICID", "Camera", "CCD", "Tmag", "RA", "Dec", "pc", "expid",
           "field", "ccdid", "qid", "filtercode", "obsjd", "btjd", "edge_arcsec"]]
    b["edge_arcsec"] = b.edge_arcsec.round(2)
    b.to_csv(ROOT / "positions.csv", index_label="node", lineterminator="\n", float_format="%.10f")
    pairs.to_csv(ROOT / "pairs.csv", index_label="pair", lineterminator="\n")
    return b, pairs


def describe(b, pairs):
    ix = pairs[["a", "b"]].to_numpy()
    a, d = ix.T
    jd = b.obsjd.to_numpy()
    bt = b.btjd.to_numpy()
    assert (b.sector.to_numpy()[a] == b.sector.to_numpy()[d]).all()
    assert (abs(b.Camera.to_numpy()[a] - b.Camera.to_numpy()[d]) >= 2).all()
    assert (abs(jd[a] - jd[d]) * 86400 >= 239.9999).all()
    assert (abs(bt[a] - bt[d]) * 86400 <= 30.0001).all()
    stars, counts = np.unique(np.sort(b.TICID.to_numpy()[ix], axis=1), axis=0, return_counts=True)
    edges = np.unique(np.sort(b.expid.to_numpy()[ix], axis=1), axis=0)
    incidence = (np.unique(edges)[:, None, None] == edges[None, :, :]).sum(axis=2)
    result = milp(-np.ones(len(edges)), integrality=1, bounds=Bounds(0, 1),
                  constraints=LinearConstraint(incidence, 0, 1))
    print("Stars, star-sectors, positions, exposures, nights:", b.TICID.nunique(),
          len(b[["sector", "TICID"]].drop_duplicates()), len(b), b.expid.nunique(),
          len(np.unique(jd.astype(int))))
    print("Trials, unique star pairs, repeated star pairs:", len(pairs), len(stars), (counts > 1).sum())
    print("Exposure pairs, maximum disjoint:", len(edges), round(-result.fun))
    print("UTC separation in seconds, min median max:", np.percentile(abs(jd[a] - jd[d]) * 86400,
                                                                    [0, 50, 100]).round(2))


if __name__ == "__main__":
    describe(*build())
