"""Fetch one complete DR24 quadrant at a time and verify the IRSA digest."""

import hashlib
import time
from pathlib import Path

import requests
from inventory import BASE, SCR


def md5(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "md5").hexdigest()


def parquet(row):
    name = Path(row.file).name
    path = SCR / name
    if path.exists() and md5(path) == row.md5:
        return path
    url = BASE + row.file
    tmp = path.with_suffix(".tmp")
    for trial in range(4):
        try:
            time.sleep(1 + trial * 5)
            start = time.monotonic()
            with requests.get(url, stream=True, timeout=(20, 150)) as src:
                src.raise_for_status()
                with tmp.open("wb") as out:
                    for part in src.iter_content(chunk_size=512 * 1024):
                        out.write(part)
            if md5(tmp) != row.md5:
                raise ValueError(f"Checksum failed for {name}")
            tmp.replace(path)
            print(
                "Fetched",
                name,
                path.stat().st_size,
                round(time.monotonic() - start, 1),
                "seconds",
                flush=True,
            )
            return path
        except (requests.RequestException, ValueError) as err:
            print("Download failed", name, str(err)[:110], flush=True)
            tmp.unlink(missing_ok=True)
            if trial == 3 or getattr(getattr(err, "response", None), "status_code", 0) in (
                403,
                429,
            ):
                raise
