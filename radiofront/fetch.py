"""Checked, serial downloads of public data releases into the ignored cache."""

import hashlib
import time
from pathlib import Path

import requests

CACHE = Path(__file__).resolve().parent / "scratch"


def source(record, filename, digest):
    CACHE.mkdir(exist_ok=True)
    file = CACHE / filename
    if not file.exists():
        url = f"https://zenodo.org/records/{record}/files/{filename}?download=1"
        temp = file.with_suffix(file.suffix + ".part")
        with requests.get(url, stream=True, timeout=(15, 120)) as r:
            r.raise_for_status()
            with temp.open("wb") as stream:
                for chunk in r.iter_content(2**19):
                    stream.write(chunk)
        time.sleep(1.5)
    else:
        temp = file
    with temp.open("rb") as stream:
        if hashlib.file_digest(stream, "sha256").hexdigest() != digest:
            raise ValueError(f"{filename} checksum mismatch")
    if temp != file:
        temp.replace(file)
    return file
