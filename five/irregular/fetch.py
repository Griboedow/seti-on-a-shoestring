"""Fetch the archived K2 stamps to a local cache and require the original hashes."""
import csv
import hashlib
from pathlib import Path
import time

import requests

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
CACHE = HERE / "scratch"


def inputs():
    digest, filename = (ROOT / "smear/inputs.sha256").read_text().splitlines()[0].split()
    url = "https://stpubdata.s3.amazonaws.com/k2/public/target_pixel_files/c15/249700000/06000/"
    yield filename, digest, url + filename
    with (ROOT / "halo_control/inputs.csv").open(newline="") as src:
        for record in csv.DictReader(src):
            yield record["file"], record["sha256"], record["url"]


def verify(file, digest):
    if hashlib.sha256(file.read_bytes()).hexdigest() != digest:
        raise ValueError(f"Unexpected SHA-256 for {file.name}")


def fetch():
    CACHE.mkdir(exist_ok=True)
    for name, digest, url in inputs():
        target = CACHE / name
        if not target.is_file():
            for n in range(3):
                try:
                    data = requests.get(url, timeout=(15, 90))
                    data.raise_for_status()
                    tmp = target.with_suffix(".part")
                    tmp.write_bytes(data.content)
                    verify(tmp, digest)
                    tmp.replace(target)
                    break
                except (requests.RequestException, ValueError) as err:
                    print(name, err, flush=True)
                    time.sleep(2**n)
        if target.is_file():
            verify(target, digest)
            print(name, target.stat().st_size, "bytes verified", flush=True)
        else:
            print("Unavailable", name, flush=True)


if __name__ == "__main__":
    fetch()
