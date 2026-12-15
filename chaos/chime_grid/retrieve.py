"""Obtain and verify three public CHIME/FRB baseband recordings."""
import argparse
import base64
import hashlib
import json
from pathlib import Path
import re
import time

import requests

HERE = Path(__file__).resolve().parent
CACHE = HERE / "scratch"
ROOT = "https://ws-cadc.canfar.net/vault/files/AstroDataCitationDOI/CISTI.CANFAR/23.0029/data"
CAT = "https://assets.chime-frb.ca/catalogs/basecat1/releases/2024v1/data/basecat1_catalog.json"
CAT_HASH = "499b5f13e6fd1ece31e67c21c12b54c5ef4eab7b5b3c0db2a48c7ca8cd91c9e4"
FILES = ["FRB20190624B_42295086_beamformed.h5", "FRB20190423A_37637444_beamformed.h5",
         "FRB20190617A_41643446_beamformed.h5"]


def selected():
    path = CACHE / "catalog.json"
    if not path.exists():
        r = requests.get(CAT, timeout=60)
        r.raise_for_status()
        assert hashlib.sha256(r.content).hexdigest() == CAT_HASH
        path.write_bytes(r.content)
    assert hashlib.sha256(path.read_bytes()).hexdigest() == CAT_HASH
    items = json.loads(path.read_bytes())

    def val(a):
        try:
            return float(a)
        except (ValueError, TypeError):
            return -1

    bright = [a for a in items if val(a["li"]) > .5 and val(a["fluence"]) > 0 and
              val(a["Time_res(s)"]) == 2.56e-6 and val(a["Duration(s)"]) >= .001]
    bright.sort(key=lambda a: -val(a["li"]) * val(a["fluence"]))
    assert len(items) == 140 and len(bright) == 4
    assert [a["tns_name"] for a in bright] == [f.split("_")[0] for f in FILES] + ["FRB20190411C"]
    return bright


def request_span(s, url, start, end):
    return s.get(url, headers={"Range": f"bytes={start}-{end}", "Accept-Encoding": "identity"},
                 timeout=(30, 90), stream=True)


def inventory(s, filename):
    url = ROOT + "/beamformed_files/" + filename
    with request_span(s, url, 0, 4095) as r:
        r.raise_for_status()
        assert r.status_code == 206 and r.content[:8] == b"\x89HDF\r\n\x1a\n"
        n = int(re.fullmatch(r"bytes 0-4095/(\d+)", r.headers["Content-Range"])[1])
        checksum = base64.b64decode(r.headers["Digest"].split("md5=")[1].split(",")[0]).hex()
        assert len(checksum) == 32
        return dict(url=url, size=n, md5=checksum)


def verify(path, info):
    assert path.stat().st_size == info["size"]
    sha, md5 = hashlib.sha256(), hashlib.md5()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(4 << 20), b""):
            sha.update(chunk)
            md5.update(chunk)
    assert md5.hexdigest() == info["md5"]
    return sha.hexdigest()


def obtain(s, filename, info):
    dest = CACHE / filename
    if dest.exists():
        return verify(dest, info)
    part = dest.with_suffix(".partial")
    size = info["size"]
    start = part.stat().st_size if part.exists() else 0
    assert start <= size
    while start < size:
        last = min(size - 1, start + (128 << 20) - 1)
        for attempt in range(5):
            try:
                with request_span(s, info["url"], start, last) as r:
                    r.raise_for_status()
                    assert r.status_code == 206
                    assert r.headers["Content-Range"] == f"bytes {start}-{last}/{size}"
                    with part.open("ab") as out:
                        for chunk in r.iter_content(2 << 20):
                            out.write(chunk)
                            start += len(chunk)
                if start != last + 1:
                    raise IOError("Truncated response")
                print(filename, start, "/", size, flush=True)
                break
            except (requests.RequestException, OSError) as exc:
                print(type(exc).__name__, start, attempt, flush=True)
                if attempt == 4:
                    raise
                time.sleep(2**attempt)
                start = part.stat().st_size if part.exists() else 0
                if start > last:
                    break
    sha = verify(part, info)
    part.rename(dest)
    return sha


def main():
    arg = argparse.ArgumentParser(description=__doc__)
    arg.add_argument("--fetch", action="store_true", help="Download missing observations")
    args = arg.parse_args()
    CACHE.mkdir(exist_ok=True)
    selected()
    saved = HERE / "sources.json"
    known = json.loads(saved.read_text()) if saved.exists() else {}
    output = {}
    with requests.Session() as s:
        for filename in FILES:
            if args.fetch:
                info = inventory(s, filename)
                print(filename, info["size"], info["md5"], flush=True)
                info["sha256"] = obtain(s, filename, info)
            else:
                info = known[filename]
                assert verify(CACHE / filename, info) == info["sha256"]
            if known:
                assert info == known[filename]
            output[filename] = info
    if not known:
        saved.write_text(json.dumps(output, indent=2) + "\n")
    print("Verified", sum(i["size"] for i in output.values()), "bytes")


if __name__ == "__main__":
    main()
