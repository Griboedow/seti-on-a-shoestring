"""Public CADC copies of the six VLASS intensity images, about 530 MB."""
from pathlib import Path
import csv
import hashlib
import time
import requests

ROOT = Path(__file__).resolve().parent
SCRATCH = ROOT / "scratch"
BASE = "https://www.cadc-ccda.hia-iha.nrc-cnrc.gc.ca/data/pub/VLASS/"
TILE = "T25t05.J060359%2B603000"
IMAGES = [(f"ql{k}", f"VLASS{k}.1.ql.{TILE}.10.2048.v1.I.iter1") for k in range(1, 5)]
IMAGES += [(f"se{k}", f"VLASS{k}.1.se.{TILE}.06.2048.v1.I.iter3") for k in (2, 3)]


def fetch(url, path):
    tmp = path.with_suffix(".part")
    for attempt in range(4):
        try:
            with requests.get(url, timeout=100, stream=True) as response:
                response.raise_for_status()
                with tmp.open("wb") as stream:
                    for part in response.iter_content(2**19):
                        stream.write(part)
            if tmp.stat().st_size < 50000000:
                raise ValueError(f"Incomplete map {tmp.stat().st_size} bytes")
            tmp.replace(path)
            return
        except (requests.RequestException, ValueError):
            if attempt == 3:
                raise
            time.sleep(3 * (attempt + 1))


def run():
    SCRATCH.mkdir(exist_ok=True)
    file = ROOT / "images.csv"
    manifest = {}
    if file.exists():
        with file.open() as stream:
            manifest = {row["name"]: row for row in csv.DictReader(stream)}
    data = []
    for name, prefix in IMAGES:
        url = BASE + prefix + ".image.pbcor.tt0.subim.fits"
        path = SCRATCH / f"{name}.fits"
        if not path.exists():
            fetch(url, path)
        with path.open("rb") as stream:
            digest = hashlib.file_digest(stream, "sha256").hexdigest()
        if manifest:
            assert digest == manifest[name]["sha256"], name
        print(name, path.stat().st_size, digest, flush=True)
        data.append(dict(name=name, url=url, bytes=path.stat().st_size, sha256=digest))
    if not manifest:
        with file.open("w", newline="") as stream:
            writer = csv.DictWriter(stream, fieldnames=data[0], lineterminator="\n")
            writer.writeheader()
            writer.writerows(data)


if __name__ == "__main__":
    run()
