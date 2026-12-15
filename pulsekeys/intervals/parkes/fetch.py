"""Retrieve only the frozen Parkes observation, without retaining redirect URLs."""

import hashlib
import json
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import requests

HERE = Path(__file__).resolve().parent
NAME = "bpsr140728_083913_beam01.sf"
URL = (
    "https://data.csiro.au/dap/ws/v2/collections/14140/downloadfile?fileName=/raw/"
    + NAME
)
CACHE = HERE.parent / "scratch" / "parkes"
FILE = CACHE / NAME
N = 1051646400
PIECE = 8 * 1024**2
MANIFEST = HERE / "manifest.json"


def download():
    CACHE.mkdir(parents=True, exist_ok=True)
    offsets = range(0, N, PIECE)
    if not FILE.exists():
        with requests.get(URL, stream=True, timeout=60) as response:
            if response.status_code != 200:
                raise RuntimeError(f"Archive returned status {response.status_code}")
            endpoint = response.url

        def fetch(start):
            path = CACHE / f"{start:010d}.part"
            stop = min(start + PIECE, N)
            if path.exists() and path.stat().st_size == stop - start:
                return path
            for attempt in range(5):
                try:
                    headers = {"Range": f"bytes={start}-{stop - 1}"}
                    with requests.get(
                        endpoint, headers=headers, stream=True, timeout=75
                    ) as r:
                        if (
                            r.status_code != 206
                            or r.headers.get("Content-Range")
                            != f"bytes {start}-{stop - 1}/{N}"
                        ):
                            raise ValueError(f"Range failed, status {r.status_code}")
                        data = r.content
                        if len(data) != stop - start:
                            raise ValueError("Incomplete range")
                        path.write_bytes(data)
                    return path
                except (requests.RequestException, ValueError):
                    time.sleep(2**attempt)
            raise RuntimeError(f"Five failures at {start}") from None

        with ThreadPoolExecutor(max_workers=6) as pool:
            parts = []
            for part in pool.map(fetch, offsets):
                parts.append(part)
                if len(parts) % 8 == 0:
                    print("Ranges", len(parts), "of", len(offsets), flush=True)
        assembled = CACHE / (NAME + ".tmp")
        with assembled.open("wb") as stream:
            for part in parts:
                stream.write(part.read_bytes())
        assembled.replace(FILE)
    if FILE.stat().st_size != N:
        raise ValueError("Incorrect file length")
    with FILE.open("rb") as stream:
        digest = hashlib.file_digest(stream, "sha256").hexdigest()
    result = {
        "project": "P574",
        "id": 848334,
        "filename": NAME,
        "doi": "https://doi.org/10.4225/08/56FBDFDF72087",
        "source": URL,
        "bytes": N,
        "sha256": digest,
    }
    if MANIFEST.exists():
        if result != json.loads(MANIFEST.read_text()):
            raise ValueError("Archive content changed")
    else:
        MANIFEST.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    for start in offsets:
        (CACHE / f"{start:010d}.part").unlink(missing_ok=True)
    print(N, digest)


if __name__ == "__main__":
    download()
