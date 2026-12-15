"""Kepler metadata selection and staging of independent short-cadence observations."""
from concurrent.futures import ThreadPoolExecutor
import xml.etree.ElementTree as ET
import time
import sys
import requests
from astropy.io import fits
from predict import HERE, SCR, np, pd, pin, save, hashlib
from laser import LAB

STARS = {7446357: "V1504 Cyg", 7659570: "V344 Lyr", 8153411: "MV Lyr",
         6183128: "V354 Lyr", 12155928: "V1104 Cyg"}
BASE = "https://stpubdata.s3.amazonaws.com/"
ORDER = ["archive.py", "sample.csv", "listings.csv", "lab_lock.json"]
FROZEN = ["metadata.json", "comparison.csv", "sky.md", "survey.py", "A.npz", "A_files.csv",
          "receivers.csv", "forecast.csv"]


def cached(name, url):
    f = SCR/name
    if not f.exists():
        for trial in range(4):
            try:
                r = requests.get(url, timeout=(15, 50))
                r.raise_for_status()
                f.write_bytes(r.content)
                break
            except requests.RequestException:
                if trial == 3:
                    raise
                time.sleep(2**trial)
    return f.read_bytes()


def products(kic):
    name = str(kic).zfill(9)
    prefix = f"kepler/public/lightcurves/{name[:4]}/{name}/"
    url = BASE+"?list-type=2&prefix="+prefix
    xml = cached(name+".xml", url)
    tree = ET.fromstring(xml)
    assert tree.findtext("{*}IsTruncated") == "false"
    available = []
    for item in tree.findall("{*}Contents"):
        key = item.findtext("{*}Key")
        size = int(item.findtext("{*}Size"))
        if key.endswith("_slc.fits") and size >= 3500000:
            assert key.startswith(prefix+"kplr"+name+"-")
            available.append((key, size))
    available.sort()
    assert len(available) >= 3
    rows = []
    for stage, ix in zip("ABC", (0, len(available)//2, len(available)-1), strict=True):
        key, size = available[ix]
        rows.append(dict(kic=kic, name=STARS[kic], stage=stage, index=ix, product=key.split("/")[-1],
                         bytes=size, url=BASE+key))
    return rows, dict(kic=kic, count=len(available), url=url, sha256=hashlib.sha256(xml).hexdigest())


def metadata():
    SCR.mkdir(exist_ok=True)
    records, lists = [], []
    with ThreadPoolExecutor(4) as pool:
        for rows, meta in pool.map(products, sorted(STARS)):
            records.extend(rows)
            lists.append(meta)
    return pd.DataFrame(records), pd.DataFrame(lists)


def read(row, online):
    target = SCR/row.product
    blob = cached(row.product, row.url) if online else target.read_bytes()
    assert len(blob) == row.bytes
    with fits.open(target, memmap=False) as f:
        h = f[0].header
        assert h["KEPLERID"] == row.kic and h["OBSMODE"].lower().startswith("short")
        data = f[1].data[:8192]
        t = np.array(data["TIME"], float)
        cad = np.array(data["CADENCENO"], int)
        flags = data["SAP_QUALITY"]
        y = np.array(data["SAP_FLUX"], np.float32)
        z = np.array(data["PDCSAP_FLUX"], np.float32)
        good = (flags == 0) & np.isfinite(t+y+z) & (y > 0) & (z > 0)
        assert len(t) == 8192 and np.all(np.diff(cad) == 1) and np.all(np.diff(t[good]) > 0)
        rec = dict(kic=row.kic, product=row.product, quarter=h["QUARTER"], release=h["DATA_REL"],
                   good=int(good.sum()), first_cadence=int(cad[0]), start=t[good][0], end=t[good][-1],
                   sha256=hashlib.sha256(blob).hexdigest())
    t[~good] = y[~good] = z[~good] = np.nan
    return rec, {f"{row.kic}_{name}": val for name, val in zip(("time", "sap", "pdc"), (t, y, z))}


def fetch(stage, online):
    assert stage in ("A", "B", "C")
    pin("lab_lock.json", LAB)
    pin("metadata.json", ORDER)
    if stage != "A":
        pin("forecast_lock.json", FROZEN)
    sample = pd.read_csv(HERE/"sample.csv")
    records, arrays = [], {}
    with ThreadPoolExecutor(4) as pool:
        for row, data in pool.map(lambda r: read(r, online), sample[sample.stage == stage].itertuples()):
            records.append(row)
            arrays.update(data)
    return pd.DataFrame(records), arrays


if __name__ == "__main__":
    for key in sys.argv[1:]:
        if key == "select":
            choices, links = metadata()
            save("sample", choices)
            save("listings", links)
            pin("metadata.json", ORDER, True)
            print(choices[["name", "stage", "product"]].to_string(index=False))
            continue
        frame, cache = fetch(key, True)
        save(key+"_files", frame)
        f = HERE/(key+".npz")
        if not f.exists():
            np.savez_compressed(f, **cache)
        with np.load(f) as old:
            for field, a in cache.items():
                np.testing.assert_array_equal(old[field], a)
        print(key, frame[["kic", "good", "start", "end"]].to_string(index=False), flush=True)
