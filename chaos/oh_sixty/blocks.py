"""Read disjoint GUPPI ranges. This module never measures power or phase."""
from concurrent.futures import ThreadPoolExecutor
import csv
from hashlib import sha256
import json
from pathlib import Path
import sys
import threading
import time

import requests

ROOT = Path(__file__).resolve().parent
SCR = ROOT / "scratch"
OLD = ROOT.parent / "polarization_angle"
sys.path.insert(0, str(ROOT.parent / "maser_targets"))
import source as raw
sys.path.pop(0)
SEQ = (2, 3, 4, 5, 7, 8, 9, 10, 11)
FIELDS = ("W3", "HIP9480")
K = range(16, 78)
LENGTH, SLOT = 516608, 131072
HEADER, STRIDE = 6400, 33069312
NAMES = ["protocol.md", "blocks.py", "files.csv", "../maser_targets/source.py",
         "../polarization_angle/files.csv", "../maser_phase_control/capture.py",
         "../repeat_sky/phases.py", "../repeat_sky/W3_sky.csv", "../repeat_link/lag.py"]
TLS = threading.local()


def check(ok, reason):
    if not ok:
        raise ValueError(reason)


def rows(name):
    with (ROOT / name).open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream))


def csv_out(name, records):
    path = ROOT / name
    if not path.exists():
        with path.open("x", encoding="utf-8", newline="") as stream:
            w = csv.DictWriter(stream, fieldnames=records[0].keys(), lineterminator="\n")
            w.writeheader()
            w.writerows(records)
    check(rows(name) == [{k: str(v) for k, v in r.items()} for r in records], f"Changed {name}")


def pin(name, names, create=False):
    rec = {}
    for item in names:
        b = (ROOT / item).read_bytes()
        if not item.endswith(".npz"):
            b = b.replace(b"\r\n", b"\n")
        rec[item] = sha256(b).hexdigest()
    path = ROOT / name
    if create and not path.exists():
        path.write_bytes((json.dumps(rec, sort_keys=True, indent=2) + "\n").encode())
    check(json.loads(path.read_text(encoding="utf-8")) == rec, f"Changed {name}")


def catalog():
    """Match the two earlier scan URLs to the archived BL file index."""
    records = json.loads((raw.CACHE / "LOH.json").read_bytes())["data"]
    lookup = {r["url"]: r for r in records}
    files = []
    for seq in SEQ:
        for field in FIELDS:
            prev, = [r for r in rows(OLD / "files.csv") if r["target"] == field and r["stage"] == "A"]
            url = prev["url"].replace(".0001.raw", f".{seq:04d}.raw")
            v = lookup[url]
            check(v["target"].strip() == field and v["size"] == STRIDE*128 and
                  v["center_freq"] == 1593.75 and int(v["mjd"]) == 57424, "Archive metadata")
            files.append(dict(seq=seq, target=field, node=3, id=v["id"], mjd=57424,
                              seconds=prev["seconds"], freq=v["center_freq"], size=v["size"],
                              head=HEADER, block=STRIDE-HEADER, md5=v["md5sum"], url=url))
    csv_out("files.csv", files)


def grid(seq):
    # All times in samples, relative to each pointing's own common scan start.
    start = (seq*128+16)*LENGTH
    b = (6*128+16)*LENGTH
    skip = (b-start) % SLOT
    slot = (start+skip-b)//SLOT
    check(skip == (seq % 2)*65536 and skip+240*SLOT <= len(K)*LENGTH, "Slot alignment")
    return start, skip, slot


def specs():
    old = rows(OLD / "files.csv")
    ids = {int(r["id"]) for r in old}
    out = rows("files.csv")
    check([(int(v["seq"]), v["target"]) for v in out] ==
          [(seq, field) for seq in SEQ for field in FIELDS], "File order")
    for v in out:
        s = int(v["seq"])
        prev, = [r for r in old if r["target"] == v["target"] and r["stage"] == "A"]
        check(int(v["id"]) not in ids and int(v["id"]) == int(prev["id"]) + 2*(s-1),
              "File ID reused or wrong scan")
        ids.add(int(v["id"]))
        check(v["url"] == prev["url"].replace(".0001.raw", f".{s:04d}.raw") and
              all(v[k] == prev[k] for k in ("freq","seconds","mjd","node","size","head","block")),
              "Wrong file metadata")
        for k in K:
            for ch in (-1, 7):
                lo, hi = raw.offsets(v, k, ch)
                origin = k*STRIDE + (0 if ch < 0 else HEADER + ch*LENGTH)
                n = HEADER if ch < 0 else LENGTH
                check((lo, hi) == (origin, origin+n-1) and hi < int(v["size"]), "Range layout")
                yield v, k, ch, lo, hi


def packet(v, k, data):
    n = 128*int(v["seq"]) + k
    idx = raw.header(v, n, data)
    cards = [data[i:i+80].decode("ascii").strip() for i in range(0, HEADER, 80)]
    d = {s[:8].strip(): s[10:].strip().strip("'").strip() for s in cards[:-1]}
    check(idx*32 == n*LENGTH and d["CAL_MODE"] == "OFF" and float(d["STT_OFFS"]) == 0.
          and abs(float(d["TBIN"])*raw.FS-1) < 1e-10, "Clock or calibration changed")
    return idx


def local(v, k, ch):
    return SCR / f"{v['id']}_{k}_{ch}.bin"


def fetch(job):
    v, k, ch, lo, hi = job
    f = local(v, k, ch)
    if not f.exists():
        if not hasattr(TLS, "session"):
            TLS.session = requests.Session()
        hdr = {"Range": f"bytes={lo}-{hi}", "Accept-Encoding": "identity"}
        for attempt in range(6):
            try:
                with TLS.session.get(v["url"], headers=hdr, stream=True, timeout=(12, 45)) as response:
                    response.raise_for_status()
                    check(response.status_code == 206 and
                          response.headers["Content-Range"] == f"bytes {lo}-{hi}/{v['size']}",
                          "Exact range required")
                    data = response.content
                if len(data) != hi-lo+1:
                    raise OSError("Truncated GUPPI range")
                f.write_bytes(data)
                break
            except OSError:
                if attempt == 5:
                    raise
                time.sleep(2**attempt)
    data = f.read_bytes()
    check(len(data) == hi-lo+1, "Cached byte length changed")
    pkt = packet(v, k, data) if ch < 0 else -1
    return dict(seq=v["seq"], target=v["target"], id=v["id"], block=k, channel=ch,
                first=lo, last=hi, packet=pkt, sha256=sha256(data).hexdigest())


def acquire():
    pin("plan.json", NAMES)
    SCR.mkdir(exist_ok=True)
    records = []
    with ThreadPoolExecutor(max_workers=4) as pool:
        for v in pool.map(fetch, specs()):
            records.append(v)
            if len(records) % 124 == 0:
                print(v["seq"], v["target"], len(records), "ranges", flush=True)
    csv_out("ranges.csv", records)


def verify_ranges(raw_data=False):
    pin("plan.json", NAMES)
    total = 0
    for job, r in zip(specs(), rows("ranges.csv"), strict=True):
        v, k, ch, lo, hi = job
        check((r["seq"], r["target"], r["id"]) == (v["seq"], v["target"], v["id"]),
              "Range belongs to a different file")
        pkt = (128*int(v["seq"])+k)*16144 if ch < 0 else -1
        check([int(r[q]) for q in ("block","channel","first","last","packet")] ==
              [k, ch, lo, hi, pkt] and len(bytes.fromhex(r["sha256"])) == 32, "Range metadata")
        total += hi-lo+1
        if raw_data:
            check(local(v,k,ch).exists(), "Missing cached range")
            check({key: str(value) for key,value in fetch(job).items()} == r, "Raw range mismatch")
    check(total == 583676928, "Data budget mismatch")


if __name__ == "__main__":
    if "--lock" in sys.argv:
        catalog()
        pin("plan.json", NAMES, True)
    if "--fetch" in sys.argv:
        acquire()
        verify_ranges()
