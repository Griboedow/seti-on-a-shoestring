"""Serial access to Q10 and Q15 long-cadence files only. Reuse relay data elsewhere."""

import hashlib
import json
import time

import numpy as np
import pandas as pd
import requests
from astropy.io import fits

from select_field import RELAY, ROOT, SCR, TARGET

BASE = "https://stpubdata.s3.amazonaws.com/kepler/public/lightcurves"
IDS = {10: "2011271113734", 15: "2013011073258"}
CHANNEL = {10: 24, 15: 40}
COLS = [
    "CADENCENO",
    "TIME",
    "SAP_QUALITY",
    "SAP_FLUX",
    "PDCSAP_FLUX",
    "SAP_BKG",
    "MOM_CENTR1",
    "MOM_CENTR2",
    "POS_CORR1",
    "POS_CORR2",
]
SESSION = requests.Session()
LAST = 0.0


def path(kic, q):
    return SCR / f"{kic}_q{q}.fits"


def source(kic, q):
    name = f"{kic:09d}"
    return f"{BASE}/{name[:4]}/{name}/kplr{name}-{IDS[q]}_llc.fits"


def fetch(kic, q):
    global LAST
    file = path(kic, q)
    assert q in IDS
    url = source(kic, q)
    if not file.exists():
        for attempt in range(5):
            time.sleep(max(0.0, LAST + 4.0 - time.monotonic()))
            LAST = time.monotonic()
            try:
                r = SESSION.get(url, timeout=(20, 90))
                if r.status_code == 404:
                    return {"kic": kic, "quarter": q, "url": url, "status": "no_LC"}
                r.raise_for_status()
                assert r.content.startswith(b"SIMPLE") and len(r.content) > 100000
                temp = file.with_suffix(".part")
                temp.write_bytes(r.content)
                temp.replace(file)
                break
            except (requests.RequestException, AssertionError) as e:
                if attempt == 4:
                    raise
                print("retry", kic, q, repr(e), flush=True)
                delay = getattr(getattr(e, "response", None), "headers", {}).get(
                    "Retry-After", "0"
                )
                time.sleep(max(30 * 2**attempt, int(delay) if delay.isdigit() else 0))
    with fits.open(file, memmap=False) as ff:
        h = ff[0].header
        assert h["KEPLERID"] == kic and h["QUARTER"] == q
        assert ff[1].header["TIMESYS"].strip() == "TDB"
        assert set(COLS).issubset(ff[1].columns.names)
        return {
            "kic": kic,
            "quarter": q,
            "url": url,
            "status": "same" if h["CHANNEL"] == CHANNEL[q] else "different",
            "bytes": file.stat().st_size,
            "sha256": hashlib.sha256(file.read_bytes()).hexdigest(),
            "channel": h["CHANNEL"],
            "module": h["MODULE"],
            "output": h["OUTPUT"],
            "kp": h["KEPMAG"],
            "rows": ff[1].header["NAXIS2"],
        }


def get_local(kic, q):
    with fits.open(path(kic, q), memmap=False) as ff:
        return {key: np.array(ff[1].data[key]) for key in COLS}


def get_relay(kic, q):
    file = RELAY / "scratch" / str(kic) / f"q{q:02d}.npz"
    meta = file.with_suffix(".json")
    if not file.exists() or not meta.exists():
        return None, None
    with np.load(file, allow_pickle=False) as data:
        values = {key: np.array(data[key]) for key in COLS}
    rec = json.loads(meta.read_text())
    assert rec["kic"] == kic and rec["quarter"] == q
    return values, rec


def main():
    SCR.mkdir(exist_ok=True)
    cats = pd.read_csv(ROOT / "cohort.csv")
    records = []
    for kic in [TARGET, *cats[cats.group.eq("local")].kepid.tolist()]:
        for q in IDS:
            row = fetch(kic, q)
            records.append(row)
            print(
                len(records),
                time.strftime("%H:%M:%S"),
                kic,
                q,
                row["status"],
                flush=True,
            )
            if kic == TARGET:
                manifest = RELAY / "scratch" / str(TARGET) / f"q{q:02d}.json"
                assert row["status"] == "same"
                if manifest.exists():
                    assert row["sha256"] == json.loads(manifest.read_text())["sha256"]
    tab = pd.DataFrame(records)
    dst = ROOT / "downloads.csv"
    if dst.exists():
        reference = pd.read_csv(dst).astype({"kic": int, "quarter": int})
        pd.testing.assert_frame_equal(tab, reference, check_dtype=False)
    else:
        tab.to_csv(dst, index=False, lineterminator="\n")
    print(tab.groupby(["quarter", "status"]).size().to_string(), int(tab.bytes.sum()))


if __name__ == "__main__":
    main()
