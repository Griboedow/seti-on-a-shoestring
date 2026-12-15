"""Check archive coverage for the intervention search, without loading holdout traces."""
from collections import Counter
import io
import json
import re
import struct
import sys
import zipfile
import zlib
import requests
import numpy as np
from scipy.io import whosmat
from archive import FILES, ROOT, SCR, TAIL, digest, part

FILES.update({8: ("54aea75a-30ba-48e4-8e9b-26d38ef2ad74", 26631819),
              11: ("948c0ac7-a90e-416e-9d68-10ec9f7e178d", 1297191)})
ZEN = {12: ("https://zenodo.org/records/6323110/files/Pulsed_Inv.zip", 414824019),
       13: ("https://zenodo.org/records/5913506/files/Sinusoidal_full_TS.zip", 210152925)}


def retrieve(i, start, stop):
    if i not in ZEN:
        return part(i, start, stop)
    url, size = ZEN[i]
    for suffix in ("?download=1", ""):
        with requests.get(url+suffix, headers={"Range": f"bytes={start}-{stop-1}"},
                          stream=True, timeout=(15, 60)) as r:
            if r.status_code == 206 and r.headers.get("Content-Range") == f"bytes {start}-{stop-1}/{size}":
                return r.content
    raise RuntimeError("Archive ranges unavailable")


def inspect(fetch=False):
    if fetch:
        SCR.mkdir(exist_ok=True)
    records = {}
    for i in [6, 7, 8, 11, 12, 13]:
        size = (ZEN if i in ZEN else FILES)[i][1]
        f = SCR/f"{i}_tail.bin"
        lo = max(0, size-TAIL)
        if fetch and not f.exists():
            f.write_bytes(retrieve(i, lo, size))
        raw = f.read_bytes()
        assert len(raw) == size-lo
        with zipfile.ZipFile(io.BytesIO(raw)) as z:
            members = z.infolist()
        names = [m.filename for m in members if not m.is_dir() and "__MACOSX" not in m.filename
                 and "/._" not in m.filename]
        entry = dict(sha256_directory_region=digest(raw), entries=len(members),
                     numpy=sum(n.endswith(".npy") for n in names))
        if i in ZEN:
            entry["url"] = ZEN[i][0]
            paths = [n for n in names if n.endswith(".mat")]
            entry["mat"] = len(paths)
            entry["gains"] = dict(sorted(Counter(re.search(r"Gain-(\d+)", n)[1] for n in paths).items()))
        if i in (11, 12):
            m = members[2]
            g = SCR/f"{i}_2.raw"
            if fetch and not g.exists():
                start = lo+m.header_offset
                chunk = retrieve(i, start, min(size, start+m.compress_size+1024))
                j, k = struct.unpack_from("<HH", chunk, 26)
                off = 30+j+k
                b = zlib.decompress(chunk[off:off+m.compress_size], -15)
                assert zlib.crc32(b) == m.CRC
                g.write_bytes(b)
            b = g.read_bytes()
            assert zlib.crc32(b) == m.CRC
            entry.update(member=m.filename, sha256_member=digest(b))
            if i == 12:
                entry["layout"] = [[s, list(shape), dtype] for s, shape, dtype in whosmat(io.BytesIO(b))]
            else:
                x = np.load(io.BytesIO(b), allow_pickle=False)
                entry["MHz_49_50_51mA_at_1p2V"] = (x[49:52, 24]/1e6).round(5).tolist()
        records[str(i)] = entry
    file = ROOT/"source_audit.json"
    if fetch and not file.exists():
        file.write_bytes((json.dumps(records, indent=2)+"\n").encode())
    assert records == json.loads(file.read_text())


if __name__ == "__main__":
    inspect("--fetch" in sys.argv)

