"""Read the earlier caches without changing them. Fetch only missing ZIP ranges."""
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
import csv
import io
import json
from pathlib import Path
import threading
import time
import zipfile

import requests


ROOT = Path(__file__).resolve().parent
SCR = ROOT / "scratch"
OLD = ROOT.parent
DATES = (58245, 58298)
BANDS = (302., 311.375, 320.75, 327., 333.25, 342.625, 352., 355.125)
TOTAL, TAIL, CHUNK = 45886898265, 8192, 12500000
URLS = ("https://zenodo.org/records/7901384/files/B1937GPs.zip",
        "https://zenodo.org/api/records/7901384/files/B1937GPs.zip/content")
MANIFEST = ROOT / "ranges.csv"
TLS = threading.local()


def check(ok, msg):
    if not ok:
        raise ValueError(msg)


def digest(path):
    with path.open("rb") as stream:
        return sha256(stream.read()).hexdigest()


def lock_protocol():
    for name, value in json.loads((ROOT / "plan.json").read_text()).items():
        body = (ROOT / name).read_bytes().replace(b"\r\n", b"\n")
        check(sha256(body).hexdigest() == value, f"Protocol mismatch in {name}")


def records(path):
    with path.open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream))


def cached(prior, start, size):
    name = f"{start}_{size}.bin"
    folder = "reference_age" if prior == "differential_tail" else prior
    return OLD / folder / "scratch" / name if prior else SCR / name


def old_ranges():
    old = {}
    for folder in ("reference_age", "differential_tail", "band_diversity"):
        for r in records(OLD / folder / "ranges.csv"):
            start = int(r["start"])
            check(start not in old, "Duplicate previous range")
            old[start] = {**r, "start": start, "bytes": int(r["bytes"]), "prior": folder}
    for r in records(OLD / "parallel_reference" / "ranges.csv"):
        saved = old[int(r["start"])]
        check(all(str(saved[k]) == v for k, v in r.items()), "Prior manifests conflict")
    return old


class Directory(io.BytesIO):
    def tell(self):
        return super().tell() + TOTAL - TAIL

    def seek(self, offset, whence=0):
        if whence == 0:
            offset -= TOTAL - TAIL
        super().seek(offset, whence)
        return self.tell()


def archive():
    old = old_ranges()
    row = old[TOTAL - TAIL]
    p = cached(row["prior"], row["start"], row["bytes"])
    check(p.stat().st_size == TAIL and digest(p) == row["sha256"], "ZIP directory mismatch")
    with zipfile.ZipFile(Directory(p.read_bytes())) as z:
        return old, {e.filename: e for e in z.infolist()}


def member(day, freq):
    return f"B1937GPs/B1937GPs_{day}_{freq:.4f}.pb"


def layout():
    old, entries = archive()
    out = [old.pop(TOTAL - TAIL)]
    for day in DATES:
        for f in BANDS:
            name = member(day, f)
            e = entries[name]
            check(e.compress_type == zipfile.ZIP_DEFLATED and e.flag_bits == 0, "ZIP format")
            n = 49 if f in (327., 352.) else 10
            base = e.header_offset
            for j in range(n):
                row = old.pop(base + j * CHUNK)
                check(row["member"] == name and row["bytes"] == CHUNK, "Prior layout mismatch")
                out.append(row)
            start = base + n * CHUNK
            end = base + (51 * CHUNK if day == 58245 else 65 + e.compress_size)
            while start < end:
                size = min(4 * CHUNK, end - start)
                out.append(dict(member=name, start=start, bytes=size, sha256="", prior=""))
                start += size
    check(not old and sum(r["bytes"] for r in out if not r["prior"]) == 6190452264,
          "Unexpected range plan")
    return out


def download(r):
    path = cached("", r["start"], r["bytes"])
    temp = path.with_suffix(".part")
    if path.exists():
        return
    if not hasattr(TLS, "session"):
        TLS.session = requests.Session()
    finish = r["start"] + r["bytes"] - 1
    for attempt in range(7):
        pos = r["start"] + (temp.stat().st_size if temp.exists() else 0)
        check(pos <= finish + 1, "Oversized partial range")
        if pos == finish + 1:
            break
        head = {"Range": f"bytes={pos}-{finish}", "Accept-Encoding": "identity"}
        pause = 2 ** (attempt + 1)
        try:
            with TLS.session.get(URLS[attempt % len(URLS)], headers=head,
                                 timeout=(15, 110), stream=True) as resp:
                cr = resp.headers.get("Content-Range", "")
                if resp.status_code != 206 or cr != f"bytes {pos}-{finish}/{TOTAL}":
                    wait = resp.headers.get("Retry-After", "")
                    if wait.isdigit():
                        pause = max(pause, int(wait))
                    raise OSError(f"HTTP {resp.status_code}, {cr!r}")
                with temp.open("ab") as stream:
                    for part in resp.iter_content(512 * 1024):
                        stream.write(part)
            if temp.stat().st_size != r["bytes"]:
                raise OSError("Truncated range")
            break
        except (requests.RequestException, OSError) as exc:
            print(f"Retry {attempt+1} for {pos}: {type(exc).__name__} {exc}", flush=True)
            if attempt == 6:
                raise
            time.sleep(pause)
    temp.rename(path)
    time.sleep(1)


def acquire():
    lock_protocol()
    SCR.mkdir(parents=True, exist_ok=True)
    layout_rows = layout()
    known = {int(r["start"]): r for r in records(MANIFEST)} if MANIFEST.exists() else {}
    new = [r for r in layout_rows if not r["prior"]]
    for r in layout_rows:
        if r["prior"]:
            p = cached(r["prior"], r["start"], r["bytes"])
            check(p.stat().st_size == r["bytes"] and digest(p) == r["sha256"],
                  f"Earlier cache mismatch at {r['start']}")
    print(f"Earlier ranges verified. {len(new)} additional spans planned.", flush=True)
    with ThreadPoolExecutor(max_workers=2) as pool:
        for j, _ in enumerate(pool.map(download, new), 1):
            if j <= 4 or j % 8 == 0:
                print(f"Acquired {j}/{len(new)}", flush=True)
    for r in new:
        p = cached("", r["start"], r["bytes"])
        check(p.stat().st_size == r["bytes"], "Wrong range size")
        r["sha256"] = digest(p)
    if known:
        check(len(known) == len(layout_rows) and all(known[r["start"]] ==
              {k: str(v) for k, v in r.items()} for r in layout_rows), "Cache mismatch")
    else:
        with MANIFEST.open("x", encoding="utf-8", newline="") as stream:
            w = csv.DictWriter(stream, fieldnames=layout_rows[0].keys(), lineterminator="\n")
            w.writeheader()
            w.writerows(layout_rows)
    print("Compressed ranges verified.", flush=True)


if __name__ == "__main__":
    acquire()
