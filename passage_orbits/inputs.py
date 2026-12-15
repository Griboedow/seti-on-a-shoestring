"""Load unmodified public clock tables and a small catalog-error supplement."""

import gzip
import hashlib
import io
import json
from pathlib import Path

import numpy as np
import pandas as pd
import requests

ROOT = Path(__file__).resolve().parent
SCR = ROOT / "scratch"
SCR.mkdir(exist_ok=True)
HOSTS = ROOT.parent / "relay" / "planets.csv"
SCHEDULES = ROOT.parent / "passage" / "schedules.csv"
FULL = ROOT.parent / "timing" / "table3.tsv.gz"
SUB = ROOT.parent / "transits" / "events.tsv.gz"
INFO = ROOT.parent / "transits" / "timing.tsv.gz"
MJD = np.array(
    [
        [54953.03815, 54962.74411],
        [54964.01099, 54997.48122],
        [55002.01748, 55090.96492],
        [55092.72221, 55181.99660],
        [55184.87774, 55274.70384],
        [55275.99115, 55370.66003],
        [55371.94733, 55461.79386],
        [55462.67251, 55552.04909],
        [55567.86468, 55634.84602],
        [55641.01696, 55738.42395],
        [55739.34343, 55832.76587],
        [55833.70579, 55930.82669],
        [55931.90966, 56014.52273],
        [56015.23787, 56105.55441],
        [56106.63736, 56203.81957],
        [56205.98550, 56303.63768],
        [56304.59804, 56390.46005],
        [56391.72690, 56423.50115],
    ]
)
QUARTERS = MJD - 54832.5
EARLY_END = QUARTERS[8, 1]
COLUMNS = "kepid,kepoi_name,koi_period,koi_period_err1,koi_period_err2,koi_time0bk,koi_time0bk_err1,koi_time0bk_err2"
URL = "https://exoplanetarchive.ipac.caltech.edu/TAP/sync"
PARAMS = {
    "query": f"select {COLUMNS} from cumulative where koi_disposition='CONFIRMED'",
    "format": "csv",
}
SUPPLEMENT = ROOT / "catalog_errors.csv"


def save(d, name):
    d.to_csv(ROOT / name, index=False, float_format="%.11g", lineterminator="\n")


def catalogs():
    d = pd.read_csv(HOSTS)
    if not SUPPLEMENT.exists():
        p = SCR / "cumulative.csv"
        if not p.exists():
            r = requests.get(URL, params=PARAMS, timeout=(15, 100))
            r.raise_for_status()
            p.write_bytes(r.content)
        a = pd.read_csv(p)
        z = d.merge(
            a,
            on=["kepid", "kepoi_name"],
            validate="one_to_one",
            suffixes=("", "_check"),
        )
        assert len(z) == len(d) == 899
        for key in ["koi_period", "koi_time0bk"]:
            assert np.allclose(z[key], z[key + "_check"], rtol=0, atol=1e-10)
            assert np.allclose(z[key + "_err1"], -z[key + "_err2"])
        save(
            z[["kepoi_name", "koi_period_err1", "koi_time0bk_err1"]],
            "catalog_errors.csv",
        )
    d = d.merge(pd.read_csv(SUPPLEMENT), on="kepoi_name", validate="one_to_one")
    assert (
        len(d) == 899 and (d[["koi_period_err1", "koi_time0bk_err1"]] > 0).values.all()
    )
    d["KOI"] = d.kepoi_name.str[1:].astype(float)
    radius = d.groupby("kepid").koi_srad.transform("median")
    d["light"] = np.sqrt(d.a_R**2 - d.koi_impact**2) * radius * 6.957e8 / 299792458 / 60
    return d, pd.read_csv(SCHEDULES)


def table(p):
    # Reuse existing snapshots. Only small catalog tables are fetched on a fresh checkout.
    if p.exists():
        content = gzip.decompress(p.read_bytes())
    else:
        manifest = ROOT.parent / (
            "timing/sources.json" if p == FULL else "transits/manifest.json"
        )
        entries = json.loads(manifest.read_text())
        spec = next(s for s in entries if s["file"] == p.name)
        cache = SCR / p.name
        if not cache.exists():
            resp = requests.get(spec["url"], timeout=150)
            resp.raise_for_status()
            cache.write_bytes(gzip.compress(resp.content, mtime=0))
        content = gzip.decompress(cache.read_bytes())
    raw = content.decode("utf-8")
    keep = "".join(
        line
        for line in raw.splitlines(True)
        if line.strip() and not line.startswith("#")
    )
    return pd.read_csv(
        io.StringIO(keep), sep="\t", skipinitialspace=True, skiprows=[1, 2]
    ), hashlib.sha256(content).hexdigest()


def early_timings(d):
    src = FULL
    a, h = table(src)
    z, j = table(INFO)
    sub, k = table(SUB)
    a = a[a.tn + 67 <= EARLY_END].copy()
    sub = sub[sub.tn + 67 <= EARLY_END]
    a = a.merge(
        d[["KOI", "kepid", "kepoi_name", "koi_period", "koi_time0bk"]],
        on="KOI",
        validate="many_to_one",
    )
    overlap = a.merge(
        sub, on=["KOI", "N"], suffixes=("", "_sub"), validate="one_to_one"
    )
    assert len(overlap) == len(a)
    for col in ["tn", "O-C", "e_O-C", "Out", "Over"]:
        assert np.allclose(
            overlap[col], overlap[col + "_sub"], rtol=0, atol=1.0e-9, equal_nan=True
        )
    metadata = z[["KOI", "KIC", "Per"]].merge(
        d[["KOI", "kepid", "koi_period"]], on="KOI", validate="one_to_one"
    )
    assert (metadata.KIC == metadata.kepid).all()
    a = a.merge(metadata[["KOI", "Per"]], on="KOI", validate="many_to_one")
    a["expected"] = a.tn + 67.0
    a["n"] = np.rint((a.expected - a.koi_time0bk) / a.koi_period).astype(int)
    a["residual"] = (a.expected - a.koi_time0bk - a.n * a.koi_period) * 1440 + a["O-C"]
    a["err"] = a["e_O-C"]
    a["good"] = (
        (a.Over == 0) & (a.Out == 0) & (a.err > 0) & np.isfinite(a.residual + a.err)
    )
    log = {
        "errors_url": requests.Request("GET", URL, params=PARAMS).prepare().url,
        "sha256_tables_uncompressed": {FULL.name: h, INFO.name: j, SUB.name: k},
        "sha256_inputs_lf": {
            p.name: hashlib.sha256(p.read_bytes().replace(b"\r\n", b"\n")).hexdigest()
            for p in (HOSTS, SCHEDULES, SUPPLEMENT)
        },
        "early_known_records": len(a),
        "common_records": len(overlap),
        "clean_records": int(a.good.sum()),
    }
    (ROOT / "inputs.json").write_text(json.dumps(log, indent=2) + "\n")
    return a


if __name__ == "__main__":
    d, s = catalogs()
    a = early_timings(d)
    print(a.shape, len(s), len(d))
