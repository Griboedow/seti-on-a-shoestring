"""Small byte windows only. Chronological GUPPI packet/byte ledger and timing."""
from concurrent.futures import ThreadPoolExecutor
import csv
import hashlib
import json
from pathlib import Path
import threading
import time

import requests

HERE = Path(__file__).resolve().parent
SCR = HERE/"scratch"
ROOT = ("http://blpd5.ssl.berkeley.edu/FRB121102_2/BLP25/"
        "blc25_guppi_57991_49387_DIAG_PSR_J0332+5434_0009.")
HEAD, N, NC, WIDTH = 6656, 524288, 64, 4
STRIDE = HEAD+N*NC*WIDTH
FHEADER, FSIZE = 404, 1759510932
FS = 2929687.5
PERIOD = .714464
CHANNEL = 32
WINDOW = 16384
BLOCKS = 1604
LOCAL = threading.local()
LIMIT = threading.Lock()
NEXT = 0.
STOP = threading.Event()


def pin(name, names, write=False):
    data = {}
    for key in names:
        b = (HERE/key).read_bytes()
        if key.endswith((".py", ".md", ".csv", ".json")):
            b = b.replace(b"\r\n", b"\n")
        data[key] = hashlib.sha256(b).hexdigest()
    f = HERE/name
    if write and not f.exists():
        f.write_bytes((json.dumps(data, indent=2, sort_keys=True)+"\n").encode())
    assert json.loads(f.read_text()) == data, name


def filespec(file):
    if file < 0:
        return ROOT+"gpuspec.0001.fil", FSIZE
    assert 0 <= file < 13  # Do not use the partial last file.
    return ROOT+f"{file:04d}.raw", STRIDE*128


def get(job, fetch=False):
    global NEXT
    file, start, count = job
    url, size = filespec(file)
    end = start+count-1
    assert 0 <= start <= end < size and 0 < count <= 4194304
    path = SCR/f"{file}_{start}_{count}.bin"
    if not path.exists():
        if not fetch:
            raise FileNotFoundError(path)
        SCR.mkdir(exist_ok=True)
        for attempt in range(3):
            with LIMIT:
                if STOP.is_set():
                    raise RuntimeError("Prior range failure")
                time.sleep(max(0., NEXT-time.monotonic()))
                NEXT = time.monotonic()+.225
            try:
                if not hasattr(LOCAL, "session"):
                    LOCAL.session = requests.Session()
                hdr = {"Range":f"bytes={start}-{end}", "Accept-Encoding":"identity"}
                with LOCAL.session.get(url, headers=hdr, timeout=(9, 40), stream=True) as resp:
                    if resp.status_code != 206 or resp.headers.get("Content-Range") != f"bytes {start}-{end}/{size}":
                        raise IOError(f"Wrong range {job}, HTTP {resp.status_code}")
                    b = resp.content
                    if len(b) != count:
                        raise IOError(f"Short range {job}")
                path.write_bytes(b)
                break
            except OSError:
                if attempt == 2:
                    STOP.set()
                    raise
                LOCAL.session.close()
                del LOCAL.session
                time.sleep(2**(attempt+1))
    b = path.read_bytes()
    assert len(b) == count
    return b


def prefetch(jobs):
    with ThreadPoolExecutor(max_workers=3) as pool:
        for i, size in enumerate(pool.map(lambda j:len(get(j, True)), jobs), 1):
            if i % 100 == 0:
                print(i, "ranges", flush=True)


def headjob(block):
    file, j = divmod(block, 128)
    return file, j*STRIDE, HEAD


def header(block, b):
    cards = [b[i:i+80].decode("ascii").strip() for i in range(0, 6560, 80)]
    assert cards[-1] == "END" and len(b) == HEAD
    h = {s[:8].strip(): s[10:].strip().strip("'").strip() for s in cards[:-1]}
    for key, value in dict(BACKEND="GUPPI", SRC_NAME="DIAG_PSR_J0332+5434",
                           BANKNAM="BLP25", FD_POLN="LIN", CAL_MODE="OFF", PKTFMT="1SFA",
                           TELESCOP="GBT", OBS_MODE="RAW", PROJID="AGBT17B_999_14").items():
        assert h[key] == value, (block, key, h[key])
    for key, value in dict(OBSFREQ=5657.71484375, OBSBW=-187.5, CHAN_BW=-FS/1e6,
                           NPOL=4, NBITS=8, OBSNCHAN=NC, SCAN=9, BLOCSIZE=N*NC*WIDTH,
                           DIRECTIO=1, OVERLAP=0, STT_IMJD=57991, STT_SMJD=49387, STT_OFFS=0,
                           STTVALID=1, PKTIDX=block*16384, PKTSIZE=8192).items():
        assert float(h[key]) == value, (block, key, h[key], value)
    assert abs(float(h["TBIN"])*FS-1) < 1e-12
    return [int(h[k]) for k in ("PKTIDX", "NPKT", "NDROP")]+[float(h["DROPBLK"])]


def receipt(job, b):
    return [*job, hashlib.sha256(b).hexdigest()]


def ledger(name, rows, extra=(), write=False):
    dst = HERE/name
    table = [["file", "first", "count", "sha256", *extra], *rows]
    if write and not dst.exists():
        with dst.open("w", newline="") as fp:
            csv.writer(fp, lineterminator="\n").writerows(table)
    with dst.open() as fp:
        assert list(csv.reader(fp)) == [[str(x) for x in row] for row in table], name


def headers(fetch=False):
    jobs = [headjob(i) for i in range(BLOCKS)]
    if fetch:
        prefetch(jobs)
    rows = []
    for block, job in enumerate(jobs):
        b = get(job)
        rows.append(receipt(job, b)+header(block, b))
    ledger("headers.csv", rows, ["packet", "received", "dropped", "dropblk"], fetch)
    bad = [i for i, row in enumerate(rows) if row[-3:] != [16384, 0, 0.]]
    print("GUPPI block headers", len(rows), "suspect", len(bad), bad[:20], flush=True)
    return bad


if __name__ == "__main__":
    headers(fetch=True)
