"""DR24 exposure opportunities from metadata, without photometry."""

import re
import time
from pathlib import Path

import numpy as np
import pandas as pd
import requests
from astropy.time import Time
from scipy.spatial import cKDTree

ROOT = Path(__file__).resolve().parent
SCR = ROOT / "scratch"
SCR.mkdir(exist_ok=True)
SECTORS = [56, 57, 58, 59, 60, *range(73, 87)]
FIELDS = [825, 826, 827, 847, 848, 849, 864]
BASE = "https://irsa.ipac.caltech.edu/data/ZTF/lc/lc_dr24/"
IBE = "https://irsa.ipac.caltech.edu/ibe/search/ztf/products/sci"
COLS = "obsjd,expid,ccdid,qid,field,filtercode,exptime,infobits,ra,dec,seeing,maglimit"
MIT = "https://tess.mit.edu/public/target_lists/2m/all_targets_S{:03d}_v1.csv"
NASA = "https://heasarc.gsfc.nasa.gov/docs/tess/sector{}_summary.html"


def meta(name, url, **params):
    p = SCR / name
    if not p.exists():
        for i in range(3):
            try:
                time.sleep(0.8 + 3 * i)
                r = requests.get(url, params=params, timeout=(15, 155))
                r.raise_for_status()
                p.write_bytes(r.content)
                break
            except requests.RequestException:
                if i == 2:
                    raise
    return p


def xyz(ra, dec):
    a, d = np.deg2rad(ra), np.deg2rad(dec)
    return np.column_stack((np.cos(a) * np.cos(d), np.sin(a) * np.cos(d), np.sin(d)))


def ztf(field):
    where = (
        f"field={field} and exptime=30 and filtercode in ('zr','zg') and obsjd "
        "between 2459823 and 2460760 and infobits>=33554432"
    )
    path = meta(f"{field}both.tbl", IBE, COLUMNS=COLS, WHERE=where)
    with path.open() as f:
        assert "QUERY_STATUS = 'OK'" in f.read(230)
        f.seek(0)
        n = next(i for i, s in enumerate(f) if not s.startswith(("\\", "|")))
    d = pd.read_csv(path, sep=r"\s+", skiprows=n, names=COLS.split(","))
    assert len(d) == int(re.search("RowsRetrieved = (\\d+)", path.read_text())[1])
    return d


def sky_windows(z):
    z["sector"] = 0
    z["offset"] = np.inf
    z["camera"] = 0
    z["ccd"] = 0
    for s in SECTORS:
        body = meta(f"sec{s}", NASA.format(s)).read_text()
        dates = re.findall(r"<td>\s*(\d{4}-\d{2}-\d{2})\s*-\s*(\d{4}-\d{2}-\d{2})\s*</td>", body)
        assert len(dates) >= 3
        lo, hi = Time(dates[0][0]).jd, Time(dates[-1][-1]).jd + 1
        if s == 85:
            hi = Time("2024-11-22").jd  # NASA page repeats the final orbit start.
        if s == 86:
            hi = Time("2024-12-19").jd  # The last orbit is absent from the table.
        d = pd.read_csv(meta("S" + str(s), MIT.format(s)), comment="#")
        tree = cKDTree(xyz(d.RA, d.Dec))
        select = z[z.obsjd.between(lo, hi)]
        dist, idx = tree.query(xyz(select.ra, select.dec))
        sep = np.rad2deg(2 * np.arcsin(dist / 2))
        keep = (sep <= 0.75) & (sep < select.offset.values)
        keys = select.index[keep]
        z.loc[keys, "sector"] = s
        z.loc[keys, "offset"] = sep[keep]
        z.loc[keys, ["camera", "ccd"]] = d.iloc[idx[keep]][["Camera", "CCD"]].to_numpy()
    return z


def candidates():
    z = sky_windows(pd.concat([ztf(f) for f in FIELDS], ignore_index=True))
    z = z[z.sector > 0].copy()
    z["rcid"] = 4 * (z.ccdid - 1) + z.qid - 1
    assert not z.duplicated(["expid", "rcid"]).any()
    z["fwhm_ok"] = z.seeing.between(0.9, 3.8) & (z.maglimit >= 18.0)
    z["night"] = (z.obsjd - 0.5).astype(int)
    z = z.sort_values(["field", "rcid", "filtercode", "expid"])
    group = ["field", "rcid", "filtercode"]
    a = z.groupby(group, as_index=False).agg(
        n=("expid", "size"),
        quality=("fwhm_ok", "sum"),
        dates=("night", "nunique"),
        angle=("offset", "mean"),
        ra=("ra", "median"),
        dec=("dec", "median"),
    )
    checks = {
        name.lstrip("./"): digest
        for digest, name in [
            line.split() for line in meta("csum", BASE + "checksum.md5").read_text().splitlines()
        ]
    }
    paths = [
        f"0/field{r.field:06d}/ztf_{r.field:06d}_{r.filtercode}_c{r.rcid // 4 + 1:02d}_q{r.rcid % 4 + 1}_dr24.parquet"
        for r in a.itertuples()
    ]
    a["file"] = paths
    a["md5"] = [checks.get(f, "") for f in paths]
    a = a[a.md5 != ""].sort_values(
        ["field", "quality", "dates", "n", "rcid", "filtercode"],
        ascending=[True, False, False, False, True, False],
    )
    a = a.drop_duplicates(["field", "rcid"])
    a["order"] = a.groupby("field").cumcount() + 1
    return a, z


def inventory():
    a, z = candidates()
    pick = a[a.order <= 12].sort_values(["order", "field"])
    overlap = z.merge(pick[["field", "rcid", "filtercode"]]).sort_values(["field", "rcid", "expid"])
    assert len(pick) == 84 and pick.filtercode.eq("zg").all()
    assert len(overlap) == 2131 and overlap.expid.nunique() == 374
    for table, name in [(pick, "queue"), (overlap, "crossings")]:
        path = ROOT / (name + ".csv")
        text = table.to_csv(index=False, float_format="%.14g")
        if path.exists():
            assert path.read_text() == text, f"{name} metadata changed"
        else:
            path.write_text(text)


if __name__ == "__main__":
    inventory()
