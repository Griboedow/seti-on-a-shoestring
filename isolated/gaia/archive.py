"""Public Gaia DR4 static selection and whole light curves, including rejected points."""

import gzip
import io
import sys
import time
import zipfile
from hashlib import sha256
from pathlib import Path

import numpy as np
import pandas as pd
import requests
from astropy.io import fits

ROOT = Path(__file__).resolve().parent
SCR = ROOT / "scratch"
SCR.mkdir(exist_ok=True)
CELLS = [
    2432,
    2113,
    2434,
    2345,
    2347,
    2339,
    2114,
    2433,
    2116,
    2440,
    2337,
    2435,
    2115,
    2076,
    2348,
    2342,
    2350,
    2077,
    1002,
    725,
    1003,
    727,
    639,
    959,
    1006,
    733,
    958,
    637,
    726,
    1001,
    724,
    1000,
    732,
    1004,
]
ESA = "https://gea.esac.esa.int/"


def write(d, name):
    buf = d.to_csv(index=False, float_format="%.17g", lineterminator="\n").encode()
    (ROOT / name).write_bytes(gzip.compress(buf, mtime=0) if name.endswith(".gz") else buf)


def read(name):
    return pd.read_csv(ROOT / name, engine="c")


def eligible(x):
    y = x[
        x.ruwe.lt(1.4)
        & x.phot_variable_best_class.isna()
        & x.phot_variable_flag.isin(["NON_VARIABLE", "POSSIBLE"])
        & x.phot_g_n_outlier.between(7, 30)
        & x.ipd_frac_multi_peak.le(2)
        & (x.phot_g_flux_mad / x.phot_g_flux_median < 0.01)
    ]
    return y.sort_values(
        ["phot_g_n_outlier", "phot_rp_mean_mag", "source_id"], ascending=[False, True, True]
    )


def filename(ids):
    names = ",".join(map(str, ids))
    return SCR / (sha256(names.encode()).hexdigest()[:16] + ".fits")


def fetch(ids):
    dest = filename(ids)
    if dest.exists():
        return dest
    params = {
        "VALID_DATA": "false",
        "ID": ",".join(map(str, ids)),
        "RELEASE": "Gaia DR4",
        "DATA_STRUCTURE": "DATAMODEL_GAIA",
        "FORMAT": "fits",
        "RETRIEVAL_TYPE": "EPOCH_PHOTOMETRY",
        "USE_ZIP_ALWAYS": "true",
    }
    r = requests.get(ESA + "data-server/data", params=params, timeout=(30, 340))
    r.raise_for_status()
    with zipfile.ZipFile(io.BytesIO(r.content)) as z:
        (part,) = [n for n in z.namelist() if n.endswith(".fits")]
        buf = z.read(part)
    assert buf.startswith(b"SIMPLE")
    with fits.open(io.BytesIO(buf)) as f:
        assert set(f[1].data["source_id"]) <= set(ids)
    dest.write_bytes(buf)
    return dest


def query(t):
    return f"""SELECT p.source_id,p.phot_g_mean_mag,p.phot_g_n_outlier,p.phot_bp_n_outlier,p.phot_rp_n_outlier,p.phot_g_n_obs,p.phot_g_flux_mad,p.phot_g_flux_median,p.phot_g_flux_min,p.phot_g_flux_max,p.phot_g_n_cal,g.ra,g.dec,g.ref_epoch,g.pmra,g.pmdec,g.phot_variable_flag,g.phot_variable_best_class,g.phot_variable_score,g.phot_rp_mean_mag,g.ruwe,g.ipd_frac_multi_peak,g.parallax,g.parallax_error,g.bp_rp
    FROM gaiadr4.all_source_photometry AS p JOIN gaiadr4.gaia_source AS g ON p.source_id=g.source_id
    WHERE p.source_id >= {t << 51} AND p.source_id < {(t + 1) << 51} AND g.source_id >= {t << 51} AND g.source_id < {(t + 1) << 51}
    AND p.phot_g_mean_mag BETWEEN 10.0 AND 14.5 AND p.phot_g_n_obs>=200 AND p.phot_g_n_outlier>=7 AND p.phot_bp_n_outlier>=1 AND p.phot_rp_n_outlier>=1 """


def static(cell):
    """The anonymous TAP service supports asynchronous queries."""
    file = SCR / f"p{cell}.csv"
    if not file.exists():
        r = requests.post(
            ESA + "tap-server/tap/async",
            data={
                "REQUEST": "doQuery",
                "LANG": "ADQL",
                "QUERY": query(cell),
                "FORMAT": "csv",
                "MAXREC": 1000000,
                "PHASE": "RUN",
            },
            allow_redirects=False,
            timeout=60,
        )
        r.raise_for_status()
        url = r.headers["Location"].replace("http://", "https://")
        for _ in range(120):
            time.sleep(8)
            state = requests.get(url + "/phase", timeout=40).text.strip()
            if state == "COMPLETED":
                r = requests.get(url + "/results/result", timeout=100)
                r.raise_for_status()
                file.write_bytes(r.content)
                break
            if state in ["ERROR", "ABORTED"]:
                raise RuntimeError(requests.get(url + "/error", timeout=40).text[-620:])
    x = pd.read_csv(file)
    assert len(x) < 1000000 and ((x.source_id.to_numpy() >> 51) == cell).all()
    return x.assign(cell=cell)


def sample(all_sources):
    picked = []
    for c in CELLS:
        x = eligible(all_sources[all_sources.cell.eq(c)]).head(72).copy()
        x["rank"] = np.arange(len(x)) + 1
        x["group"] = (x["rank"] - 1) // 24
        picked.append(x)
    return pd.concat(picked, ignore_index=True)


def selection():
    all_sources = pd.concat([static(c) for c in CELLS], ignore_index=True).sort_values("source_id")
    assert all_sources.source_id.is_unique
    write(all_sources, "catalog.csv.gz")
    s = sample(all_sources)
    write(s, "sample.csv.gz")
    print(len(all_sources), len(eligible(all_sources)), len(s), flush=True)
    return s


def chunks(s):
    for group in range(3):
        for cell in CELLS:
            ids = s.loc[(s.cell == cell) & (s.group == group), "source_id"].tolist()
            if ids:
                yield cell, group, ids


def convert(file):
    x = fits.getdata(file, 1)
    cols = [
        "source_id",
        "transit_id",
        "g_obs_time",
        "g_n_obs",
        "g_flux",
        "bp_flux",
        "rp_flux",
        "transit_acq_flags",
        "transit_proc_flags",
    ]
    if fits.getheader(file, 1).get("EXTNAME") == "BULK":
        return pd.DataFrame({c: x[c].astype(x[c].dtype.newbyteorder("=")) for c in x.names})
    d = pd.DataFrame({c: x[c].astype(x[c].dtype.newbyteorder("=")) for c in cols})
    flags = np.vstack(x["phot_ccd_proc_flags"])
    for j in range(1, 10):
        d[f"af{j}"] = flags[:, j]
    d["bp_flag"] = flags[:, 10]
    d["rp_flag"] = flags[:, 11]
    return d


def collect(s):
    parts = []
    log = []
    for cell, group, ids in chunks(s):
        p = filename(ids)
        item = {
            "cell": cell,
            "group": group,
            "batch": p.stem,
            "expected": len(ids),
            "sources": 0,
            "transits": 0,
            "sha256": "",
        }
        if p.exists():
            d = convert(p)
            assert set(d.source_id) <= set(ids)
            item["source"] = (
                "Parquet" if fits.getheader(p, 1).get("EXTNAME") == "BULK" else "DataLink"
            )
            item.update(
                sources=d.source_id.nunique(),
                transits=len(d),
                sha256=sha256(p.read_bytes()).hexdigest(),
            )
            parts.append(d)
        log.append(item)
    return pd.concat(parts, ignore_index=True).sort_values(
        ["source_id", "transit_id"]
    ), pd.DataFrame(log)


def finalize(s):
    d, b = collect(s)
    assert not d.duplicated(["source_id", "transit_id"]).any()
    print("Total visits", len(d), "stars", d.source_id.nunique())
    write(b, "batches.csv")
    write(d, "epochs.csv.gz")


def rebuild():
    from delivery import check, stage

    s = read("sample.csv.gz")
    b = read("batches.csv")
    requested = set(b.loc[b.source == "DataLink", "batch"])
    for _, _, ids in chunks(s):
        if filename(ids).stem in requested:
            p = fetch(ids)
            assert fits.getheader(p, 1).get("EXTNAME") != "BULK"
            time.sleep(2)
    stage()
    write(check(), "overlap.csv")
    finalize(s)


if __name__ == "__main__":
    if "--select" in sys.argv:
        selection()
    elif "--combine" in sys.argv:
        finalize(read("sample.csv.gz"))
    else:
        rebuild()
