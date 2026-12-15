"""Download and verify the original Westerbork release without unpacking or scoring it."""
from concurrent.futures import ThreadPoolExecutor
from hashlib import md5, sha256
from pathlib import Path
from threading import local
import time

import requests

ROOT = Path(__file__).resolve().parent
CACHE = ROOT / "scratch"
TARGET = CACHE / "wb_data.tar.gz"
URL = "https://zenodo.org/api/records/10552561/files/wb_data.tar.gz/content"
SIZE = 1_938_561_778
MD5 = "e552f6845c7a04187c3baede23e76500"  # Published record checksum
SHA256 = "8879f9d73177468735507b50c1c58df8955ff1eb34003f13d612682b11fd20dd"
CHUNK = 16 * 1024**2
TLS = local()


def fetch(start):
    end = min(start + CHUNK, SIZE) - 1
    filename = CACHE / f"wb_{start:010d}.chunk"
    n = end - start + 1
    if filename.exists() and filename.stat().st_size == n:
        return filename
    if not hasattr(TLS, "session"):
        TLS.session = requests.Session()
    for attempt in range(7):
        wait = 2 ** (attempt + 1)
        try:
            headers = {"Range": f"bytes={start}-{end}", "Accept-Encoding": "identity"}
            with TLS.session.get(URL, headers=headers, stream=True, timeout=(15, 90)) as res:
                retry_after = res.headers.get("Retry-After", "")
                if retry_after.isdigit():
                    wait = max(wait, int(retry_after))
                if res.status_code != 206 or res.headers.get("Content-Range") != f"bytes {start}-{end}/{SIZE}":
                    raise IOError(f"HTTP {res.status_code}, wrong or missing Content-Range")
                data = res.content
                if len(data) != n:
                    raise IOError("Truncated range")
                temp = filename.with_suffix(".partial")
                temp.write_bytes(data)
                temp.replace(filename)
                return filename
        except (OSError, requests.RequestException) as exc:
            if attempt == 6:
                raise
            print(f"Retrying offset {start} in {wait} s ({exc})", flush=True)
            time.sleep(wait)


def check(path):
    if path.stat().st_size != SIZE:
        raise IOError(f"Wrong length for {path}")
    m, s = md5(), sha256()
    with path.open("rb") as stream:
        for buf in iter(lambda: stream.read(1024**2), b""):
            m.update(buf)
            s.update(buf)
    if m.hexdigest() != MD5 or s.hexdigest() != SHA256:
        raise IOError(f"Wrong digest for {path}. Verify cached chunks before reuse.")
    print(f"Verified {SIZE} bytes, MD5 {m.hexdigest()}, SHA-256 {s.hexdigest()}", flush=True)


def main():
    CACHE.mkdir(exist_ok=True)
    if TARGET.exists():
        check(TARGET)
        return
    starts = range(0, SIZE, CHUNK)
    chunks = []
    with ThreadPoolExecutor(max_workers=3) as pool:
        for i, part in enumerate(pool.map(fetch, starts), 1):
            chunks.append(part)
            if i % 4 == 0 or i == len(starts):
                print(f"{i}/{len(starts)} ranges", flush=True)
    assembled = CACHE / "wb_data.tar.gz.partial"
    with assembled.open("wb") as stream:
        for part in chunks:
            stream.write(part.read_bytes())
    check(assembled)
    assembled.replace(TARGET)
    for part in chunks:
        part.unlink()


if __name__ == "__main__":
    main()
