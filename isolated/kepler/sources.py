"""Public K2 target and ZTF exposure metadata for both simultaneous tests."""

import threading
import time
from hashlib import sha256
from pathlib import Path

import numpy as np
import pandas as pd
import requests
from scipy.spatial import cKDTree

ROOT = Path(__file__).resolve().parent
SCR = ROOT / "scratch"
SCR.mkdir(exist_ok=True)
K2BASE = "https://stpubdata.s3.amazonaws.com/k2/public/"
EPIC = "https://mast.stsci.edu/api/v0.1/Download/file?uri=mast:K2/url/missions/k2/catalogs/k2_ktc_epic_science_v.csv.gz"
BAR = "https://ndownloader.figshare.com/files/13308293"
IBE = "https://irsa.ipac.caltech.edu/ibe/search/ztf/products/sci?POS={}&SIZE=20&WHERE=obsjd%3E{}%20and%20obsjd%3C{}"
SURVEY = {
    17: ("ztfobs", "203,-8", 2458179.52, 2458246.62),
    19: ("c19obs", "347,-4", 2458361, 2458387.6),
}
QUADS = ["field", "ccdid", "qid"]
THREAD = threading.local()


def fetch(url, timeout=100):
    if not hasattr(THREAD, "session"):
        THREAD.session = requests.Session()
    for delay in [0, 2, 8, 25]:
        r = None
        if delay:
            time.sleep(delay)
        try:
            r = THREAD.session.get(url, timeout=(15, timeout))
            r.raise_for_status()
            return r.content
        except requests.RequestException:
            if delay == 25 or (r is not None and r.status_code == 404):
                raise


def cached(name, url):
    p = SCR / name
    if not p.exists():
        p.write_bytes(fetch(url, 180))
    return p


def save(d, name):
    compression = {"method": "gzip", "mtime": 0} if str(name).endswith(".gz") else None
    d.to_csv(ROOT / name, index=False, compression=compression)


def metadata():
    path = ROOT.parents[1] / "secondlook/k2/scratch/epic.gz"
    if not path.exists():
        path = cached("epic.gz", EPIC)
    assert (
        sha256(path.read_bytes()).hexdigest()
        == "df206d99f6ea98ffba4cd79ab91e87fc5ceb24d4debd4e08261b4b79451f07e3"
    )
    cols = [
        "ktc_k2_id",
        "sci_ra",
        "sci_dec",
        "sci_campaign",
        "sci_archive_class",
        "kp",
        "sci_crowdsap",
        "sci_Cdpp6_0",
    ]
    d = pd.read_csv(path, usecols=cols, low_memory=False)
    d = d[(d.sci_archive_class == "KLC") & d.sci_campaign.isin(SURVEY)].copy()
    d = d.drop(columns="sci_archive_class").rename(
        columns={
            "ktc_k2_id": "epic",
            "sci_ra": "ra",
            "sci_dec": "dec",
            "sci_campaign": "campaign",
            "sci_crowdsap": "crowd",
            "sci_Cdpp6_0": "cdpp",
        }
    )
    assert not d.duplicated(["campaign", "epic"]).any()
    return d


def space(k):
    cat = pd.read_csv(cached("bar.csv", BAR), dtype={"TIC": "string", "Gaia ID": "string"}).rename(
        columns={
            "K2 EPIC": "epic",
            "Simbad Type": "kind",
            "RA": "tess_ra",
            "Dec": "tess_dec",
            "TIC": "tic",
            "Gaia ID": "gaia",
        }
    )
    cat = cat[["epic", "tic", "gaia", "tess_ra", "tess_dec", "Tmag", "kind"]]
    a = cat.merge(k[k.campaign == 19], on="epic", validate="1:1")
    assert len(a) == 171
    a["stellar"] = (
        a.Tmag.between(10, 16) & (a.crowd >= 0.85) & ~a.kind.isin(["Galaxy", "Seyfert_1"])
    )
    save(a, "overlap.csv")
    return a


def exposures(camp):
    file, pos, t0, t1 = SURVEY[camp]
    text = cached(file, IBE.format(pos, t0, t1)).read_text().splitlines()
    start = next(i for i, row in enumerate(text) if row.startswith("|"))
    columns = [x.strip() for x in text[start].strip("|").split("|")]
    starts = np.flatnonzero([i == "|" for i in text[start]])
    keep = [
        "ra",
        "dec",
        "obsjd",
        "exptime",
        "field",
        "ccdid",
        "qid",
        "fid",
        "pid",
        "expid",
        "infobits",
        "crval1",
        "crval2",
        "crpix1",
        "crpix2",
        "cd11",
        "cd12",
        "cd21",
        "cd22",
    ]
    raw = [
        tuple(row[starts[j] + 1 : starts[j + 1]].strip() for j in map(columns.index, keep))
        for row in text[start + 4 :]
        if row.strip()
    ]
    d = pd.DataFrame(raw, columns=keep).apply(pd.to_numeric)
    assert d.pid.is_unique and len(d) == int(text[1].split("=")[-1])
    return d


def project(k, f):
    """Project onto a linearized WCS for scheduling only. Exclude 30 edge pixels."""
    u, v = k.ra.values, k.dec.values
    tree = cKDTree(np.column_stack([u, v]))
    a, b = [], []
    for j, r in enumerate(f.itertuples()):
        idx = np.array(tree.query_ball_point([r.ra, r.dec], 0.86), int)
        if not len(idx):
            continue
        du = (u[idx] - r.crval1) * np.cos(np.deg2rad(r.crval2))
        dv = v[idx] - r.crval2
        det = r.cd11 * r.cd22 - r.cd21 * r.cd12
        x = (r.cd22 * du - r.cd12 * dv) / det + r.crpix1
        y = (r.cd11 * dv - r.cd21 * du) / det + r.crpix2
        ok = (abs(x - 1536.5) < 1506) & (abs(y - 1540.5) < 1510)
        if ok.any():
            a.extend(idx[ok])
            b.extend([j] * sum(ok))
    return f.iloc[b].copy().assign(epic=k.epic.values[a])


def ground(k):
    tiles, sources, visits, frames = [], [], [], []
    for c in SURVEY:
        d = k[k.campaign.eq(c) & k.kp.between(12.8, 16) & (k.crowd >= 0.95) & (k.cdpp <= 1200)]
        f = exposures(c)
        projected = project(d, f[f.fid.isin([1, 2])])
        ranking = projected.infobits < 33554432
        if c == 19:
            ranking &= projected.obsjd.between(2458369.6, 2458377.1, inclusive="left")
        p = projected[ranking].copy()
        score = p.groupby(QUADS).agg(count=("pid", "size"), stars=("epic", "nunique")).reset_index()
        score = score.sort_values(["count", *QUADS], ascending=[False, True, True, True])
        score["rank"] = np.arange(1, len(score) + 1)
        chosen = score.head(80)
        tiles.append(score.assign(campaign=c))
        keys = p.merge(chosen[QUADS], on=QUADS)
        s = d[d.epic.isin(keys.epic)].copy()
        sources.append(s)
        a = projected[projected.epic.isin(s.epic)].merge(chosen[QUADS], on=QUADS)
        a["ranked"] = a.infobits < 33554432
        if c == 19:
            a["ranked"] &= a.obsjd.between(2458369.6, 2458377.1, inclusive="left")
        visits.append(a[["epic", "pid", "ranked"]].assign(campaign=c))
        frames.append(
            f[f.pid.isin(a.pid)][
                ["pid", "expid", "obsjd", "exptime", *QUADS, "fid", "infobits"]
            ].assign(campaign=c)
        )
        print(c, len(k[k.campaign == c]), len(d), len(s), len(a), len(keys), flush=True)
    save(pd.concat(tiles), "tiles.csv")
    save(pd.concat(visits).sort_values(["campaign", "epic", "pid"]), "scheduled.csv.gz")
    save(pd.concat(frames).sort_values(["campaign", "pid"]), "frames.csv.gz")
    g = pd.concat(sources)
    save(g, "stars.csv.gz")
    return g


if __name__ == "__main__":
    d = metadata()
    t = space(d)
    print("Sector 2", len(t), t.stellar.sum(), flush=True)
    g = ground(d)
    print("Overlap between arms", len(set(g.epic) & set(t.epic)))
