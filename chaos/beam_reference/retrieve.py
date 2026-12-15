"""Fetch only the beam records. File IDs, byte counts and MD5 from Figshare v1."""
from hashlib import md5
from pathlib import Path
import requests

ROOT = Path(__file__).resolve().parent
FILES = {
    4: (52122041, 70915977, "365cb3dc463527cda2a04c23a7b4ae35"),
    6: (52122047, 86914329, "93c9918c9a264db213c9bdfebe9888b1"),
    7: (52122050, 86887425, "85cd652bba4de4d721d0b126f587f484"),
}


def fetch(record):
    ident, count, digest = FILES[record]
    path = ROOT / "scratch" / f"rec1_{record:03d}.mat"
    path.parent.mkdir(exist_ok=True)
    if not path.exists():
        part = path.with_suffix(".part")
        with requests.get(f"https://ndownloader.figshare.com/files/{ident}",
                          stream=True, timeout=90) as r:
            r.raise_for_status()
            with part.open("wb") as file:
                for data in r.iter_content(1 << 20):
                    file.write(data)
        if part.stat().st_size != count or md5(part.read_bytes()).hexdigest() != digest:
            raise ValueError(f"Bad download {part}")
        part.replace(path)
    if path.stat().st_size != count or md5(path.read_bytes()).hexdigest() != digest:
        raise ValueError(f"Bad file {path}")
    return path
