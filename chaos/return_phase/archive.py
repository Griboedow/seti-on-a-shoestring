"""Download verified byte ranges, including one header for each block used."""
from concurrent.futures import ThreadPoolExecutor
import hashlib
from pathlib import Path
import time

import numpy as np
import requests

HERE = Path(__file__).resolve().parent
CACHE = HERE/"scratch"
ROOT = "https://storage.googleapis.com/gbt_guppi/blc3_guppi_"
FILES = {"VOYAGER1": ("57386_VOYAGER1_0004.0000.raw", "87dc2ad744b18e51397e1d27b37a22a5", 512, 8493.75),
         "HIP113357": ("57388_HIP113357_0010.0000.raw", "dfd55f96e8b9f6387bd01ef09ffb9fca", 0, 1593.75)}
V, H = FILES
SIZE, HEAD, BLOCK = 16929030144, 6400, 132251648
N = BLOCK//64//4
STEP = (N-512)//8
FS = 2929687.5
DT = STEP/FS
CHANNELS = (6, 7, 57, 56)


def sha(b):
    return hashlib.sha256(b).hexdigest()


def read_range(job):
    source, block, ch = job
    name, tag, overlap, centre = FILES[source]
    start = block*(HEAD+BLOCK)
    size = HEAD if ch < 0 else N*4
    if ch >= 0:
        start += HEAD+4*N*ch
    stop = start+size-1
    url = ROOT+name
    path = CACHE/f"{source}_{block}_{ch}.bin"
    if not path.exists():
        for i in range(4):
            try:
                hdr = {"Range":f"bytes={start}-{stop}", "Accept-Encoding":"identity"}
                with requests.get(url, headers=hdr, stream=True, timeout=(8, 24)) as r:
                    r.raise_for_status()
                    assert r.status_code == 206 and r.headers["Content-Range"] == f"bytes {start}-{stop}/{SIZE}"
                    assert r.headers["ETag"].strip('"') == tag
                    b = r.content
                    assert len(b) == size
                path.write_bytes(b)
                break
            except requests.RequestException:
                if i == 3:
                    raise
                time.sleep(i+1)
    b = path.read_bytes()
    assert len(b) == size
    row = dict(source=source, block=block, channel=ch, start=start, end=stop,
               sha256=sha(b), url=url, etag=tag)
    if ch < 0:
        cards = [b[i:i+80].decode("ascii").strip() for i in range(0, HEAD, 80)]
        assert cards[-1] == "END"
        d = {s[:8].strip(): s[10:].strip().strip("'").strip() for s in cards[:-1]}
        assert d["SRC_NAME"] == source and d["PKTFMT"] == "1SFA"
        for k, v in dict(OBSFREQ=centre, NPOL=4, NBITS=8, OBSNCHAN=64, DIRECTIO=0, NDROP=0,
                         BLOCSIZE=BLOCK, OVERLAP=overlap, CHAN_BW=FS/1e6, PKTSIZE=8192,
                         PKTIDX=block*(N-overlap)//32).items():
            assert float(d[k]) == v, (source, block, k, d[k], v)
        row.update(pktidx=int(d["PKTIDX"]), mjd=int(d["STT_IMJD"]), seconds=int(d["STT_SMJD"]))
    return row


def get(source, blocks, channels):
    CACHE.mkdir(exist_ok=True)
    jobs = [(source, i, c) for i in blocks for c in (-1, *channels)]
    with ThreadPoolExecutor(4) as pool:
        return list(pool.map(read_range, jobs))


def data(source, indices, ch):
    overlap = FILES[source][2]
    arrays = [np.fromfile(CACHE/f"{source}_{i}_{ch}.bin", dtype=np.int8).reshape(N, 2, 2) for i in indices]
    if overlap:
        for a,b in zip(arrays, arrays[1:]):
            assert np.array_equal(a[-overlap:], b[:overlap])
    x = np.concatenate([a[:N-overlap] for a in arrays]).astype(np.float32)
    return x[..., 0]+1j*x[..., 1]


if __name__ == "__main__":
    get(V, range(2), CHANNELS)
    for c in CHANNELS:
        print(c, data(V, range(2), c).shape)
