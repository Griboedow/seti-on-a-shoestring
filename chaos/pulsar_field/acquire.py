"""Download exact byte ranges and retain compact receipts. All times refer to sample zero."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import hashlib
import json
import time
import requests
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
SCR = HERE/"scratch"
URL = "https://data.camras.nl/pulsars/2023-01-08_1328_B1642-03.sigmf-data"
ETAG = "2cb417800-5f3f5ff980d71"
SIZE = 12000000000
FS = 20000000
P = .387669564
DM = 35.7380333
N, T = 1024, 256
SAMPLES = N*T
IDX = {"A": 24, "B": 344, "C": 696}
FREQ = 438+np.fft.fftfreq(N)*20
OFFSETS = np.rint(4148.808*DM*(FREQ**-2-448.**-2)*FS/N).astype(int)
SPAN = (OFFSETS.max()+T)*N


def digest(b):
    return hashlib.sha256(b).hexdigest()


def request(job):
    name, sample, count = job
    path = SCR/(name+".bin")
    first = 2*int(sample)
    last = first+2*int(count)-1
    assert 0 <= first < last < SIZE
    if not path.exists():
        for i in range(5):
            try:
                headers = {"Range": f"bytes={first}-{last}", "Accept-Encoding": "identity"}
                with requests.get(URL, headers=headers, stream=True, timeout=(12, 65)) as r:
                    r.raise_for_status()
                    assert r.status_code == 206 and r.headers["Content-Range"] == f"bytes {first}-{last}/{SIZE}"
                    assert r.headers["ETag"].strip('"') == ETAG
                    blob = r.content
                if len(blob) != 2*count:
                    raise IOError("Truncated archive response")
                path.write_bytes(blob)
                break
            except OSError:
                if i == 4:
                    raise
                time.sleep(i+1)
    blob = path.read_bytes()
    assert len(blob) == 2*count
    return dict(name=name, first=first, last=last, sha256=digest(blob))


def jobs(stage, longitude=None):
    if stage == "pilot":
        edges = np.rint(np.arange(17)*P*FS).astype(int)
        return [(f"pilot{i}", s, e-s) for i, (s, e) in enumerate(zip(edges[:-1], edges[1:]))]
    return [(f"{stage}{i}_{off}", int(round((i+longitude+.5*off)*P*FS))-SAMPLES//2, SPAN)
            for i in range(IDX[stage], IDX[stage]+32) for off in (0, 1)]


def fetch(stage, longitude=None):
    SCR.mkdir(parents=True, exist_ok=True)
    with ThreadPoolExecutor(max_workers=4) as pool:
        rows = list(pool.map(request, jobs(stage, longitude)))
    receipt = HERE/(stage+"_ranges.csv")
    df = pd.DataFrame(rows)
    if receipt.exists():
        assert pd.read_csv(receipt).equals(df)
    else:
        df.to_csv(receipt, index=False, lineterminator="\n")
    print(stage, len(rows), int((df["last"]-df["first"]+1).sum()), flush=True)


def raw(name):
    x = np.fromfile(SCR/(name+".bin"), dtype=np.int8).astype(np.float32)
    return x.view(np.complex64)


def lock(name, files, create=False):
    f = HERE/(name+"_lock.json")
    expected = {p: digest((HERE/p).read_bytes().replace(b"\r\n", b"\n")) for p in files}
    if create and not f.exists():
        f.write_bytes((json.dumps(expected, indent=2)+"\n").encode())
    assert json.loads(f.read_text()) == expected


if __name__ == "__main__":
    fetch("pilot")
