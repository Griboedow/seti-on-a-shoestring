"""Use ESA columnar deliveries for both counters and source properties."""

import time
from hashlib import sha256
from pathlib import Path

import pandas as pd
import pyarrow.parquet as pq
import requests
from bulk import REGIONS, ROOT, SCR, get
from scan import write

BASE = "https://cdn.gea.esac.esa.int/Gaia/gdr4/"
CATS = {"GaiaSource": "GaiaSource/", "AllSourcePhotometry": "All-source/AllSourcePhotometry/"}
FIELDS = {
    "GaiaSource": [
        "source_id",
        "ra",
        "dec",
        "ref_epoch",
        "pmra",
        "pmdec",
        "phot_variable_flag",
        "phot_variable_best_class",
        "phot_variable_score",
        "phot_rp_mean_mag",
        "ruwe",
        "ipd_frac_multi_peak",
        "parallax",
        "parallax_error",
        "bp_rp",
        "phot_g_mean_mag",
    ],
    "AllSourcePhotometry": [
        "source_id",
        "phot_g_mean_mag",
        "phot_g_n_outlier",
        "phot_bp_n_outlier",
        "phot_rp_n_outlier",
        "phot_g_n_obs",
        "phot_g_n_cal",
    ],
}


def listings(name, region):
    url = BASE + CATS[name]
    p = SCR / ("sizes" + name)
    if not p.exists():
        r = requests.get(url + "_data_file_sizes.txt", timeout=90)
        r.raise_for_status()
        p.write_bytes(r.content)
    for line in p.read_text().splitlines():
        if f"region={region}/" in line:
            path, n = line.split()
            yield url + path[2:], int(n)


def cache(name, region):
    for url, n in listings(name, region):
        cols = FIELDS[name]
        dest = SCR / ("subset_" + Path(url).name)
        if not dest.exists():
            p, _ = get(url, n, columns=cols, footer=2**20, workers=1)
            tab = pq.read_table(p, columns=cols, use_threads=False)
            pq.write_table(tab, dest.with_suffix(".tmp"), compression="zstd")
            dest.with_suffix(".tmp").replace(dest)
            p.unlink()
            print(time.strftime("%H:%M:%S", time.gmtime()), dest.name, len(tab), flush=True)
            time.sleep(2)


def load(name, region):
    for url, n in listings(name, region):
        dest = SCR / ("subset_" + Path(url).name)
        yield pd.read_parquet(dest)


def fetch(events):
    results = []
    manifest = []
    for region, d in events.groupby(events.file.str.split("_").str[1], sort=False):
        cats = {}
        for name in CATS:
            cache(name, region)
            tables = []
            for (url, n), u in zip(listings(name, region), load(name, region), strict=True):
                path = SCR / Path(url).with_suffix(".log").name
                manifest.append(
                    {
                        "region": region,
                        "catalog": name,
                        "url": url,
                        "rows": len(u),
                        "segments_sha256": sha256(path.read_bytes()).hexdigest(),
                    }
                )
                tables.append(u[u.source_id.isin(d.source_id)].copy())
            cats[name] = pd.concat(tables, ignore_index=True)
        a = cats["AllSourcePhotometry"]
        g = cats["GaiaSource"].drop(columns=["phot_g_mean_mag"])
        results.append(a.merge(g, on="source_id", how="left", validate="1:1"))
    c = pd.concat(results, ignore_index=True).sort_values("source_id")
    assert c.source_id.is_unique
    return c, pd.DataFrame(manifest)


if __name__ == "__main__":
    for area in REGIONS:
        for key in CATS:
            cache(key, area)
    e = pd.read_csv(ROOT / "events.csv.gz")
    c, m = fetch(e)
    write(c, ROOT / "catalog.csv.gz")
    write(m, ROOT / "tables.csv")
