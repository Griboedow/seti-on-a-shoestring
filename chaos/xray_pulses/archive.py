"""Build the metadata panel, pin the order, then stage NICER cleaned events."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import hashlib
import io
import json
import sys
import time
import xml.etree.ElementTree as ET
import requests
import pandas as pd
from astropy.io.votable import parse_single_table
from astropy.time import Time

HERE = Path(__file__).resolve().parent
SCR = HERE/"scratch"
TAP = "https://heasarc.gsfc.nasa.gov/xamin/vo/tap/sync"
QUERY = "select obsid,name,time,end_time,exposure,num_fpm,prnb,ra,dec from nicermastr where ((ra between 170.05 and 170.55 and dec between -60.9 and -60.4) or (ra between 254.25 and 254.65 and dec between 35.10 and 35.55)) and exposure between 1500 and 9000 order by time"
BASE = "https://nasa-heasarc.s3.us-east-1.amazonaws.com/"
ORDER = ["archive.py", "design.md", "listings.csv", "selection.csv"]
FROZEN = ["selection.json", "protocol.md", "fold.py", "test_words.py",
          "A_manifest.csv", "A_blocks.csv", "A_pulses.npz", "A_scores.csv"]


def pin(lock, names, create=False):
    f = HERE/lock
    values = {}
    for key in names:
        b = (HERE/key).read_bytes()
        if not key.endswith(".npz"):
            b = b.replace(b"\r\n", b"\n")
        values[key] = hashlib.sha256(b).hexdigest()
    if create and not f.exists():
        f.write_bytes((json.dumps(values, indent=2)+"\n").encode())
    assert json.loads(f.read_text()) == values


def compare(name, frame):
    pd.testing.assert_frame_equal(pd.read_csv(HERE/(name+".csv")), frame, check_dtype=False,
                                  check_exact=False, rtol=2.e-8, atol=1.e-7)


def save(name, frame):
    f = HERE/(name+".csv")
    if not f.exists():
        frame.to_csv(f, index=False, lineterminator="\n", float_format="%.15g")
    compare(name, frame)


def get(name, url, params=None):
    f = SCR/name
    if not f.exists():
        for trial in range(4):
            try:
                r = requests.get(url, params=params, timeout=(15, 90))
                r.raise_for_status()
                f.write_bytes(r.content)
                break
            except requests.RequestException:
                if trial == 3:
                    raise
                time.sleep(2**trial)
    return f.read_bytes()


def listing(row):
    obsid = str(row.obsid)
    day = Time(row.time, format="mjd").strftime("%Y_%m")
    prefix = f"nicer/data/obs/{day}/{obsid}/xti/event_cl/"
    key = prefix+f"ni{obsid}_0mpu7_cl.evt.gz"
    xml = get(obsid+".xml", BASE, {"list-type": "2", "prefix": prefix})
    matches = [z for z in ET.fromstring(xml).findall("{*}Contents") if z.findtext("{*}Key") == key]
    assert len(matches) == 1
    return dict(name=row.name, obsid=int(obsid), mjd=row.time, seconds=row.exposure,
                bytes=int(matches[0].findtext("{*}Size")), url=BASE+key,
                xml_sha256=hashlib.sha256(xml).hexdigest())


def order():
    raw = get("tap.xml", TAP, dict(REQUEST="doQuery", LANG="ADQL", QUERY=QUERY))
    table = parse_single_table(io.BytesIO(raw)).to_table().to_pandas().rename(columns={"DataLinkID": "obsid"})
    with ThreadPoolExecutor(4) as pool:
        listings = pd.DataFrame(pool.map(listing, table[table.name.isin(["Cen_X-3", "Her_X-1"])].itertuples()))
    sample = listings[listings.bytes >= 20000000].copy().reset_index(drop=True)
    sample["stage"] = sample.groupby("name").cumcount().map(dict(enumerate("ABCD")))
    assert sample.groupby("name").size().to_dict() == {"Cen_X-3": 4, "Her_X-1": 3}
    return listings, sample


def selected(stage):
    pin("selection.json", ORDER)
    if stage != "A":
        pin("lock.json", FROZEN)
    sample = pd.read_csv(HERE/"selection.csv")
    return sample[sample.stage == stage]


def receive(row):
    blob = get(str(row.obsid)+".evt.gz", row.url)
    assert len(blob) == row.bytes and blob[:2] == b"\x1f\x8b"
    return dict(name=row.name, obsid=row.obsid, size=len(blob), sha256=hashlib.sha256(blob).hexdigest())


if __name__ == "__main__":
    SCR.mkdir(exist_ok=True)
    for stage in sys.argv[1:]:
        if stage == "select":
            rows, keep = order()
            save("listings", rows)
            save("selection", keep)
            pin("selection.json", ORDER, True)
            print(keep[["name", "obsid", "bytes", "stage"]].to_string(index=False), flush=True)
        else:
            assert stage in ("A", "B", "C", "D")
            with ThreadPoolExecutor(2) as pool:
                frame = pd.DataFrame(pool.map(receive, selected(stage).itertuples()))
            save(stage+"_manifest", frame)
            print(frame.to_string(index=False), flush=True)
