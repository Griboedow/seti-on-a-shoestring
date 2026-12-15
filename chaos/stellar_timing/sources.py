"""Build the Konkoly / Kepler short cadence panel without reading photometry."""
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import hashlib
import re
import json
import time
import sys
import xml.etree.ElementTree as ET
import requests
import pandas as pd
import numpy as np

HERE = Path(__file__).resolve().parent
SCR = HERE/"scratch"
CAT = "https://kik.konkoly.hu/data_en.html"
BASE = "https://stpubdata.s3.amazonaws.com/"
STARS = {6186029: ("V445 Lyr", .5130907), 6070714: ("V784 Cyg", .5340941),
         9947026: ("V2470 Cyg", .5485905)}
PLAN = ["design.md", "sources.py", "sample.csv", "selection.csv", "sources.csv"]


def get(url):
    for attempt in range(4):
        try:
            r = requests.get(url, timeout=(12, 45))
            r.raise_for_status()
            return r.content
        except requests.RequestException:
            if attempt == 3:
                raise
            time.sleep(2**attempt)


def cached(name, url):
    path = SCR/name
    if not path.exists():
        path.write_bytes(get(url))
    data = path.read_bytes()
    return data, dict(name=name, url=url, sha256=hashlib.sha256(data).hexdigest())


def list_products(ident):
    prefix = f"kepler/public/lightcurves/{ident[:4]}/{ident}/"
    xml, src = cached(ident+".xml", BASE+"?list-type=2&prefix="+prefix)
    tree = ET.fromstring(xml)
    assert tree.findtext("{*}IsTruncated") == "false"
    products = []
    for item in tree.findall("{*}Contents"):
        key = item.findtext("{*}Key")
        if key.endswith("_slc.fits"):
            assert key.startswith(prefix+"kplr"+ident+"-")
            products.append(dict(kic=int(ident), product=key.split("/")[-1],
                                 bytes=int(item.findtext("{*}Size")), url=BASE+key))
    return sorted(products, key=lambda x: x["product"]), src


def build():
    SCR.mkdir(exist_ok=True)
    html, first = cached("konkoly.html", CAT)
    body = html.decode("utf-8").split('<a name="KeplerBLRRL">')[-1].split('<a name="KPP_RRL">')[0]
    ids = re.findall(r'data/table_kplr(\d{9})\.tailor-made\.dat', body)
    assert len(ids) == len(set(ids)) == 36
    provenance, sample, selected = [first], [], []
    with ThreadPoolExecutor(max_workers=5) as pool:
        for ident, (rows, src) in zip(ids, pool.map(list_products, ids), strict=True):
            kic = int(ident)
            provenance.append(src)
            sample.append(dict(kic=kic, months=len(rows), retained=len(rows) >= 9))
            if len(rows) < 9:
                continue
            name, period = STARS[kic]
            for stage, group in zip("ABC", np.array_split(np.arange(len(rows)), 3), strict=True):
                for i in group:
                    selected.append({**rows[i], "name": name, "period": period, "stage": stage})
    return {"sample": pd.DataFrame(sample), "sources": pd.DataFrame(provenance),
            "selection": pd.DataFrame(selected)}


def table(frame, name):
    f = HERE/(name+".csv")
    if f.exists():
        pd.testing.assert_frame_equal(pd.read_csv(f), frame, check_dtype=False, check_exact=False,
                                      atol=1e-8, rtol=1e-8)
    else:
        frame.to_csv(f, index=False, lineterminator="\n", float_format="%.13g")
    return pd.read_csv(f)


def pin(filename, names, create=False):
    f = HERE/filename
    expected = {name: hashlib.sha256((HERE/name).read_bytes().replace(b"\r\n", b"\n")).hexdigest()
                for name in names}
    if create and not f.exists():
        f.write_bytes((json.dumps(expected, indent=2)+"\n").encode())
    assert json.loads(f.read_text()) == expected


if __name__ == "__main__":
    for key, frame in build().items():
        table(frame, key)
    pin("design.json", PLAN, True)
    print(frame.groupby(["name", "stage"]).size())
