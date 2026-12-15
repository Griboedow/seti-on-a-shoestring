"""Read just the beginning of each selected Zenodo ZIP member, without full ZIPs."""
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
from pathlib import Path
import io
import json
import struct
import time
import zipfile
import zlib

import numpy as np
import requests

HERE = Path(__file__).resolve().parent
SCR = HERE / "scratch"
BASE = "https://zenodo.org/records/14146078/files/R_{}.zip"
COARSE = tuple(range(1, 102, 5))
ROWS = 8192


def file_hash(path):
    return sha256(path.read_bytes().replace(b"\r\n", b"\n")).hexdigest()


def record(name, obj):
    path = HERE / name
    if not path.exists():
        path.write_bytes((json.dumps(obj, indent=2, sort_keys=True) + "\n").encode())
    if json.loads(path.read_text()) != obj:
        raise ValueError(f"{name} differs from the fixed record")


class Tail(io.BytesIO):
    """Expose absolute ZIP offsets without allocating the missing prefix."""

    def __init__(self, data, start):
        super().__init__(data)
        self.start = start

    def seek(self, offset, whence=0):
        return self.start + super().seek(offset - (self.start if whence == 0 else 0), whence)

    def tell(self):
        return self.start + super().tell()


def request(r, span):
    for attempt in range(5):
        try:
            with requests.get(BASE.format(r), headers={"Range": "bytes=" + span},
                              stream=True, timeout=(15, 50)) as resp:
                if resp.status_code != 206:
                    raise RuntimeError(f"Expected HTTP 206, got {resp.status_code}")
                interval, size = resp.headers["Content-Range"].split()[1].split("/")
                start, end = map(int, interval.split("-"))
                expected = str(start) + "-" + str(end)
                if span == "-65536":
                    if end + 1 != int(size) or end - start + 1 != 65536:
                        raise ValueError("Bad ZIP tail range")
                elif expected != span:
                    raise ValueError("Server returned a different range")
                data = resp.content
                if len(data) != end - start + 1:
                    raise IOError("Truncated HTTP range")
                return start, data
        except (requests.RequestException, OSError, RuntimeError) as exc:
            if attempt == 4:
                raise
            print(f"Retrying {r} {span} ({exc})", flush=True)
            time.sleep(3 * 2**attempt)


def directory(r, fetch):
    path = SCR / f"R{r}.tail"
    if not path.exists() and fetch:
        start, data = request(r, "-65536")
        path.write_bytes(struct.pack("<Q", start) + data)
    b = path.read_bytes()
    with zipfile.ZipFile(Tail(b[8:], struct.unpack("<Q", b[:8])[0])) as z:
        names = {m.filename: m for m in z.infolist()}
    for exp in [2, 3]:
        prefix = f"R_{r}/Exp_{exp}/Muestra_"
        assert {k for k in names if k.startswith(prefix)} == {f"{prefix}{i}.dat" for i in range(1, 203)}
    return names


def decode(raw, member):
    if raw[:4] != b"PK\x03\x04" or member.compress_type != zipfile.ZIP_DEFLATED:
        raise ValueError("Unexpected ZIP compression or local header")
    n, m = struct.unpack_from("<HH", raw, 26)
    if raw[30:30+n].decode("ascii") != member.filename:
        raise ValueError("Different member at this byte offset")
    data = zlib.decompressobj(-15).decompress(raw[30+n+m:], 600_000)
    lines = data.splitlines(keepends=True)[:ROWS]
    if len(lines) != ROWS or not lines[-1].endswith(b"\n"):
        raise ValueError("Member prefix does not contain 8192 complete rows")
    return b"".join(lines)


def path_for(r, exp, i):
    return SCR / f"r{r}_e{exp}_m{i:03d}.part"


def obtain(r, exp, indices, fetch=False):
    SCR.mkdir(exist_ok=True)
    names = directory(r, fetch)
    jobs = sorted(set(indices) | {203-i for i in indices})

    def read(i):
        path = path_for(r, exp, i)
        m = names[f"R_{r}/Exp_{exp}/Muestra_{i}.dat"]
        if not path.exists() and fetch:
            off = m.header_offset
            _, raw = request(r, f"{off}-{off + 262143}")
            decode(raw, m)
            path.write_bytes(raw)
            print("Acquired", path.name, flush=True)
        raw = path.read_bytes()
        rows = decode(raw, m)
        return path.name, dict(member=m.filename, start=m.header_offset, length=len(raw),
                               sha256=sha256(raw).hexdigest(), rows_sha256=sha256(rows).hexdigest())

    with ThreadPoolExecutor(max_workers=4) as pool:
        return dict(pool.map(read, jobs))


def array(r, exp, i):
    m = directory(r, False)[f"R_{r}/Exp_{exp}/Muestra_{i}.dat"]
    rows = decode(path_for(r, exp, i).read_bytes(), m)
    x = np.loadtxt(io.BytesIO(rows))
    if x.shape != (ROWS, 6) or not np.isfinite(x).all():
        raise ValueError("Expected finite 8192 x 6 matrix")
    return x


if __name__ == "__main__":
    record("acquisition.json", {p: file_hash(HERE / p) for p in ["protocol.md", "archive.py"]})
    obtain(70, 2, COARSE, fetch=True)
