"""Retrieve the public Gaia DR4 XP PhotPipe library in a local cache."""

import hashlib
import shutil
import time
import zipfile
from pathlib import Path

import requests

URL = (
    "https://anonftp.cosmos.esa.int/pub/GAIA_PUBLIC_DATA/Gaia_DR4/gaia-dr4-gaiaxpy.zip"
)
SIZE = 1877405276
ZIP_SHA = "fcfb403d5404c198930fbf6f9d4bdd9a2e22fe0bd1f8ab3676f5b698a82cc2eb"
H5_SHA = "7b88933b282d72bba8dbb8b90aa59cf9ec43a36e3e3e92285cf0cf88840b0523"
DIR = Path(__file__).resolve().parent / "scratch" / "xp"
ZIP = DIR / "gaia-dr4-gaiaxpy.zip"
FILE = DIR / "calibrations.h5"


def obtain():
    DIR.mkdir(exist_ok=True, parents=True)
    part = DIR / "library.part"
    if not ZIP.exists():
        for trial in range(5):
            n = part.stat().st_size if part.exists() else 0
            if n == SIZE:
                break
            print(f"Starting from byte {n:,}", flush=True)
            try:
                with requests.get(
                    URL,
                    headers={"Range": f"bytes={n}-", "Accept-Encoding": "identity"},
                    stream=True,
                    timeout=(15, 120),
                ) as reply:
                    reply.raise_for_status()
                    if reply.status_code == 206:
                        assert reply.headers.get("Content-Range", "").startswith(
                            f"bytes {n}-"
                        )
                    else:
                        assert n == 0 and reply.status_code == 200
                    print(
                        reply.status_code,
                        reply.headers.get("Content-Range"),
                        flush=True,
                    )
                    with part.open("ab") as out:
                        for chunk in reply.iter_content(2**20):
                            out.write(chunk)
                            if out.tell() // (2**27) > n // (2**27):
                                n = out.tell()
                                print(f"{n:,} of {SIZE:,}", flush=True)
            except requests.RequestException as exc:
                print(exc, flush=True)
                time.sleep(10 + trial * 10)
        if part.stat().st_size != SIZE:
            raise OSError("Incomplete download. Rerun to resume.")
        part.replace(ZIP)
    with ZIP.open("rb") as stream:
        if hashlib.file_digest(stream, "sha256").hexdigest() != ZIP_SHA:
            raise ValueError("Unexpected Gaia DR4 calibration archive version")
    with zipfile.ZipFile(ZIP) as z:
        print([(i.filename, i.file_size) for i in z.infolist()])
        for name in z.namelist():
            if "readme" in name.lower() and not name.startswith("__MACOSX"):
                print(z.read(name).decode(errors="replace")[:2000])
        (key,) = [
            name for name in z.namelist() if name.lower().endswith((".h5", ".hdf5"))
        ]
        if not FILE.exists():
            tmp = DIR / "calibration.part"
            with z.open(key) as src, tmp.open("wb") as stream:
                shutil.copyfileobj(src, stream, 2**20)
            tmp.replace(FILE)
    with FILE.open("rb") as stream:
        if hashlib.file_digest(stream, "sha256").hexdigest() != H5_SHA:
            raise ValueError("Unexpected extracted calibration library version")
    return FILE


if __name__ == "__main__":
    obtain()
