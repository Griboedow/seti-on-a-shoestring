"""OGLE clocks and static Gaia cross-match. Run first for an archive refresh."""

import gzip
import time
from hashlib import sha256
from pathlib import Path

import pandas as pd
import requests
from astropy.coordinates import SkyCoord

HERE = Path(__file__).resolve().parent
SCR = HERE / "scratch"
SCR.mkdir(exist_ok=True)
ID = "source_id"


def write(t, name):
    text = t.to_csv(index=False, float_format="%.16g", lineterminator="\n").encode()
    (HERE / name).write_bytes(gzip.compress(text, mtime=0) if name.endswith(".gz") else text)


def clocks():
    urls = {
        "old": "https://www.astrouw.edu.pl/ogle/ogle3/OIII-CVS/lmc/ecl/",
        "": "https://www.astrouw.edu.pl/ogle/ogle4/OCVS/lmc/ecl/",
    }
    inputs = []
    for tag, url in urls.items():
        for file in ("ecl.dat", "ident.dat"):
            path = SCR / (tag + file)
            if not path.exists():
                r = requests.get(url + file, timeout=90)
                r.raise_for_status()
                path.write_bytes(r.content)
            inputs.append(
                {
                    "file": path.name,
                    "url": url + file,
                    "size": path.stat().st_size,
                    "sha256": sha256(path.read_bytes()).hexdigest(),
                }
            )
    write(pd.DataFrame(inputs), "ogle_files.csv")

    def columns(name, headers, idx=None):
        return pd.read_csv(
            SCR / name, sep=r"\s+", names=headers.split(), usecols=idx, na_values=["-"]
        )

    iv = columns("ecl.dat", "star i v p t dep dep2")
    names = columns("ident.dat", "star type ra dec", [0, 1, 2, 3])
    iii = columns("oldecl.dat", "star p3 t3", [0, 3, 4])
    q = iv.merge(names, on="star", validate="1:1").merge(iii, on="star", validate="1:1")
    q["df"] = abs(q.p3 / q.p - 1)
    q["t3"] += 2450000
    q["err"] = abs((q.t3 - q.t) / q.p - ((q.t3 - q.t) / q.p).round())
    t = q[
        (q["type"] == "NC")
        & q.i.between(14, 18.3)
        & q.v.between(14, 18.7)
        & q.p.between(1, 20)
        & q.dep.ge(0.6)
        & (q.err < 0.035)
        & (q.df < 0.001)
    ].copy()
    old = columns("oldident.dat", "star field number ra3 dec3", [0, 1, 2, 4, 5])
    t = t.merge(old, on="star", validate="1:1").reset_index(drop=True)
    s = SkyCoord(t.ra.values, t.dec.values, unit=("hourangle", "deg"))
    h = SkyCoord(t.ra3.values, t.dec3.values, unit=("hourangle", "deg"))
    t["sep34"] = h.separation(s).arcsec
    print(len(iv), len(q), len(t), "old-new worst separation", t.sep34.max(), flush=True)
    assert len(t) == 513
    write(t, "clocks.csv")
    return t


def cones(pos):
    """Fixed cone groups. Group 7 was split after TAP queue limits."""
    plan = [(str(j), slice(j * 50, j * 50 + 50)) for j in range(11) if j != 7]
    plan.extend(
        [
            ("7a", slice(350, 375)),
            ("7baa", slice(375, 381)),
            ("7bab", slice(381, 387)),
            ("7bba", slice(387, 393)),
            ("7bbb", slice(393, 400)),
        ]
    )
    data = []
    for name, ids in plan:
        path = SCR / f"coords_or{name}.csv"
        chunk = pos[ids]
        query = (
            "select g.source_id,g.ra,g.dec,g.phot_g_mean_mag from gaiadr4.gaia_source as g where "
        )
        query += " OR ".join(
            f"1=contains(point('ICRS',g.ra,g.dec),circle('ICRS',{ra:.9f},{dec:.9f},0.0008333333333))"
            for ra, dec in zip(chunk.ra.deg, chunk.dec.deg)
        )
        if not path.exists():
            r = requests.post(
                "https://gea.esac.esa.int/tap-server/tap/async",
                data={
                    "REQUEST": "doQuery",
                    "LANG": "ADQL",
                    "QUERY": query,
                    "FORMAT": "csv",
                    "MAXREC": 100000,
                    "PHASE": "RUN",
                },
                timeout=45,
                allow_redirects=False,
            )
            r.raise_for_status()
            url = r.headers["Location"].replace("http://", "https://")
            for _ in range(60):
                time.sleep(8)
                r = requests.get(url + "/phase", timeout=30)
                r.raise_for_status()
                if r.text.strip() == "COMPLETED":
                    r = requests.get(url + "/results/result", timeout=120)
                    r.raise_for_status()
                    assert r.content.startswith(b"source_id,")
                    path.write_bytes(r.content)
                    break
                if r.text.strip() in ["ERROR", "ABORTED"]:
                    raise ValueError(url)
        data.append(pd.read_csv(path))
    return pd.concat(data).drop_duplicates(ID)


def match(t):
    pos = SkyCoord(t.ra.values, t.dec.values, unit=("hourangle", "deg"))
    assert pos.match_to_catalog_sky(pos, nthneighbor=2)[1].arcsec.min() > 6
    x = cones(pos)
    obs = SkyCoord(x.ra.values, x.dec.values, unit="deg")
    i, r, _ = obs.match_to_catalog_sky(pos)
    x["star"] = t.star.values[i]
    x["separation"] = r.arcsec
    x = x.sort_values(["star", "separation"])
    x["near"] = x.groupby("star").star.transform("size")
    write(x, "cones.csv.gz")
    z = x[x.separation <= 0.7]
    z = z[~z.star.duplicated(keep=False) & ~z.source_id.duplicated(keep=False)].copy()
    z["isolated"] = (z.near == 1) & (z.separation <= 0.35)
    write(z, "sample.csv")
    print(len(x), "catalog rows", len(z), "matched", z.isolated.sum(), "isolated", flush=True)


if __name__ == "__main__":
    match(clocks())
