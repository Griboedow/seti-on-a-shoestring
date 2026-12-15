"""Build the optical-orbit sample and propagate Gaia DR3 to the input epochs."""
from pathlib import Path
import hashlib
import re
import time
import numpy as np
import pandas as pd
import requests
from requests.adapters import HTTPAdapter
from urllib3.util.retry import Retry

ROOT = Path(__file__).resolve().parent
CACHE = ROOT / "cache"
CACHE.mkdir(exist_ok=True)
RK = "https://wwwmpa.mpa-garching.mpg.de/RKcat/"
GAIA = "https://gea.esac.esa.int/tap-server/tap/sync"
SESSION = requests.Session()
SESSION.mount("https://", HTTPAdapter(max_retries=Retry(
    total=3, backoff_factor=2, status_forcelist=[429, 500, 502, 503, 504])))
# Parsons et al. 2021, arXiv:2101.08792 Table 2, magnetic binaries with a
# measured period. The last field is the quoted magnetic field in MG.
PARSONS = {
    "J0303+0054": (0.1344376668, "8"),
    "J0750+4943": (0.17300847, "98 or 196"),
    "J0837+3830": (0.1325, "65"),
    "J0853+0720": (0.15021618, "84"),
    "0922+1333": (0.1683125, "66/81"),
    "WX LMi": (0.1159229, "60/68"),
    "IL Leo": (0.05709, "42"),
    "J1206+5100": (0.1576726, "108 or 216"),
    "V379 Vir": (0.0614081, "7"),
    "J1250+1549": (0.05995, "20"),
    "PZ Vir": (0.11022, "64"),
    "J1452+2045": (0.106265437, "300"),
    "J1514+0744": (0.061610, "36"),
    "MQ Dra": (0.182985, "60"),
    "J2048+0050": (0.175, "62"),
    "J2229+1853": (0.1891844, "84"),
}
EXTRA = {
    "J0750+4943": ("07 50 15.11", "+49 43 33.2"),
    "J1452+2045": ("14 52 38.12", "+20 45 11.9"),
    "J2229+1853": ("22 29 18.95", "+18 53 40.2"),
}


def download(filename, url, query=None, start=None):
    f = CACHE / filename
    params = {} if query is None else dict(
        REQUEST="doQuery", FORMAT="csv", QUERY=query, LANG="ADQL")
    if not f.exists():
        r = SESSION.get(url, params=params, timeout=180)
        r.raise_for_status()
        if start is not None and not r.content.startswith(start):
            raise ValueError(f"{filename} bad response {r.text[:220]}")
        f.write_bytes(r.content)
        time.sleep(1.0)
    return f


def degrees(ra, dec):
    h, m, s = map(float, ra.split())
    d, a, b = map(float, dec.split()[:3])
    return (h + (m + s / 60) / 60) * 15, np.copysign(abs(d) + (a + b / 60) / 60, d)


def orbits():
    rows = []
    for cat, p, sp in (("cbcat", 8, 11), ("pcbcat", 6, 8)):
        lines = download(cat, RK + cat, start=b"Object Name").read_text(
            encoding="latin-1").splitlines()
        for row, row2 in zip(lines, lines[1:]):
            a, b = row.split("|"), row2.split("|")
            if len(a) <= sp or len(b) <= sp or not re.match(r"^\s*\d", a[2]):
                continue
            if not b[2].startswith(("+", "-")):
                continue
            name = a[0].strip()
            flags = [x.strip() for x in a[3:5] + b[3:5] if x.strip()]
            if name in PARSONS:
                group, (period, field) = "magWD", PARSONS[name]
            else:
                if cat == "cbcat" and "AM" in flags:
                    group = "polar"
                elif (cat == "pcbcat" and "DS" in flags
                      and a[sp].strip().startswith(("K", "M"))
                      and b[sp].strip().startswith(("D", "WD"))):
                    group = "detached"
                else:
                    continue
                if not re.fullmatch(r"[0-9.]+", a[p].strip()):
                    continue
                period, field = float(a[p]), ""
                if not 0.04 < period < 0.8:
                    continue
            rows.append((name, group, period, field, " ".join(flags),
                         *degrees(a[2], b[2]), 2000))
    for name, pos in EXTRA.items():
        rows.append((name, "magWD", *PARSONS[name], "Parsons", *degrees(*pos), 2000))
    assert {r[0] for r in rows if r[1] == "magWD"} == set(PARSONS)
    rows += [
        ("AR Sco", "pulsar", 0.14853528, "", "Marsh", 245.44704, -22.88622, 2000),
        ("LHS 1817", "target", 0.30992678, "", "Winters", 91.3751525, 60.8194011, 2016),
    ]
    d = pd.DataFrame(rows, columns=["name", "group", "period_d", "field_MG", "class",
                                    "ra0", "dec0", "epoch"])
    assert d.name.is_unique
    return d.sort_values("name").reset_index(drop=True)


def gaia(d):
    data = []
    for j in range(0, len(d), 12):
        batch = d.iloc[j:j + 12]
        cones = " OR ".join(
            f"1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{s.ra0:.7f},{s.dec0:.7f},0.006))"
            for s in batch.itertuples())
        query = ("SELECT source_id,ra,dec,parallax,parallax_error,pmra,pmdec,"
                 "phot_g_mean_mag,bp_rp,ruwe FROM gaiadr3.gaia_source WHERE " + cones)
        key = hashlib.sha256(query.encode()).hexdigest()[:12]
        f = download(f"gaia_{key}.csv", GAIA, query, b"source_id,")
        entries = pd.read_csv(f, dtype={"source_id": str})
        for s in batch.itertuples():
            dt = (s.epoch - 2016) / 1000
            rho = np.hypot((entries.ra - s.ra0) * 3600 * np.cos(np.radians(s.dec0))
                           + dt * entries.pmra.fillna(0),
                           (entries.dec - s.dec0) * 3600 + dt * entries.pmdec.fillna(0))
            sort = np.argsort(rho)
            ix = sort.iloc[0]
            vals = entries.iloc[ix].to_dict()
            vals.update(name=s.name, offset_asec=rho.iloc[ix],
                        next_asec=min(20., rho.iloc[sort.iloc[1]]) if len(sort) > 1 else 20.)
            data.append(vals)
    return d.merge(pd.DataFrame(data), on="name")


def main():
    all_orbits = orbits()
    print("Optical sample", all_orbits.groupby("group").size().to_dict(), flush=True)
    d = gaia(all_orbits)
    # RKcat specifies J2000 coordinates, not always the observing epoch.
    # A few nearby, fast-moving systems lie on earlier parts of their tracks.
    x = (d.ra - d.ra0) * 3600 * np.cos(np.radians(d.dec0))
    y = (d.dec - d.dec0) * 3600
    u, v = d.pmra / 1000, d.pmdec / 1000
    dt = np.clip(-(x * u + y * v) / (u ** 2 + v ** 2), 1920 - 2016, 2000 - 2016)
    d["nearest_year"] = 2016 + dt
    d["track_asec"] = np.hypot(x + u * dt, y + v * dt)
    d["track_match"] = ((d.epoch == 2000) & (d.offset_asec > 3) & (d.offset_asec <= 9)
                       & (d.next_asec > d.offset_asec + 3) & (d.track_asec <= 2))
    spatial = ((d.offset_asec <= 3.) & (d.next_asec > 3.)) | d.track_match
    d["selected"] = (spatial &
                     (d.parallax >= 1000 / 300) & (d.parallax >= 5 * d.parallax_error)
                     & d.pmra.notna() & d.pmdec.notna())
    d.to_csv(ROOT / "selection.csv", index=False, float_format="%.13g")
    keep = d[d.selected]
    keep.to_csv(ROOT / "sample.csv", index=False, float_format="%.13g")
    print("Gaia selection", keep.groupby("group").size().to_dict(), flush=True)
    for k, g in keep.groupby("group"):
        print(k, ", ".join(g.name))


if __name__ == "__main__":
    main()
