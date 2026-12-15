"""P981 Vela metadata and bounded download helpers. Running this file checks metadata only."""
import hashlib
from pathlib import Path
import threading
import time
import warnings

from astropy.io import fits
import numpy as np
import requests

ROOT = Path(__file__).resolve().parent / "scratch" / "p981"
ROOT.mkdir(parents=True,exist_ok=True)
URL = "https://data.csiro.au/dap/ws/v2/collections/38422/downloadfile?fileName=raw/"
SIZE = 24428586240
TABLE = 25920
STRIDE = 872448552
META = 33320
BLOCK = 524288
NROW = 28
NCHAN = 416
SAMPLE = 4 * NCHAN
TLS = threading.local()


def name(i):
    assert i in range(11)
    return f"uwl_181116_134631_{i}.sf"


def get(i, start, n):
    """Return exactly n bytes from an explicitly specified range. No automatic payload reads."""
    assert 0 < n <= 64 * 1024**2 and 0 <= start and start + n <= SIZE
    if not hasattr(TLS, "session"):
        TLS.session = requests.Session()
        TLS.redirect = {}
    end = start + n - 1
    url = URL + name(i)
    for retry in range(5):
        try:
            headers = {"Range": f"bytes={start}-{end}", "Accept-Encoding": "identity"}
            with TLS.session.get(TLS.redirect.get(i, url), stream=True, headers=headers,
                                 timeout=(15, 75)) as r:
                if r.status_code != 206 or r.headers.get("Content-Range") != f"bytes {start}-{end}/{SIZE}":
                    raise IOError(f"unexpected range {r.status_code} {r.headers.get('Content-Range')}")
                data = r.content
                if len(data) != n:
                    raise IOError("short read")
                TLS.redirect[i] = r.url
                return data
        except (requests.RequestException, OSError):
            TLS.redirect.pop(i, None)
            if retry == 4:
                raise
            time.sleep(2**retry)


def prefix(i):
    path = ROOT / (name(i) + ".meta")
    if not path.exists():
        path.write_bytes(get(i, 0, TABLE + META))
    arr = path.read_bytes()
    assert len(arr) == TABLE + META
    return arr


def rowmeta(i, row):
    """Read the 33320 bytes preceding a row's samples. First-row metadata are local."""
    assert row in range(NROW)
    if row == 0:
        data = prefix(i)[TABLE:]
    else:
        f = ROOT / f"{name(i)}.row{row:02d}"
        if not f.exists():
            f.write_bytes(get(i, TABLE + row*STRIDE, META))
        data = f.read_bytes()
    assert len(data) == META
    info = np.frombuffer(data, ">f8", count=5)
    freq = np.frombuffer(data, ">f8", count=SAMPLE, offset=40)
    w, off, scl = np.frombuffer(data, ">f4", count=SAMPLE*3, offset=40 + 8*SAMPLE).reshape(3, -1)
    np.testing.assert_array_equal(freq[:NCHAN], 4028 - 8*np.arange(NCHAN))
    assert np.all(freq[NCHAN:] == 0) and np.all(w[NCHAN:] == 0)
    return info, freq[:NCHAN], w[:NCHAN], off.reshape(4, NCHAN), scl.reshape(4, NCHAN)


def spans(i, first, n):
    """Yield (row, sample_in_row, nsamp, byte_start, byte_count) for an explicit sample window."""
    assert i in range(10) and 0 <= first and 0 < n <= NROW*BLOCK - first
    while n:
        row, start = divmod(first, BLOCK)
        count = min(n, BLOCK-start, 32000)
        yield row, start, count, TABLE + row*STRIDE + META + start*SAMPLE, count*SAMPLE
        first += count
        n -= count


def audit(i):
    data = prefix(i)
    with warnings.catch_warnings():
        warnings.filterwarnings("ignore", message="File may have been truncated")
        with fits.open(ROOT / (name(i)+".meta")) as f:
            a = f[0].header
            h = f["SUBINT"].header
            assert a["PROJID"] == "P981" and a["SRC_NAME"] == "J0835-4510"
            assert (a["RA"], a["DEC"]) == ("08:35:20.600", "-45:10:34.800")
            assert (a["FD_POLN"], a["FD_HAND"], a["BE_PHASE"], a["BE_DCC"]) == ("LIN", -1, 1, 1)
            assert a["CHAN_DM"] == 67.97 and a["STT_IMJD"] == 58438
            assert (h["NSUBOFFS"], h["NAXIS1"], h["NAXIS2"]) == (i*NROW, STRIDE, NROW)
            assert h["POL_TYPE"] == "AABBCRCI" and h["TDIM10"] == "(416,4,524288)"
            assert (h["TBIN"], h["ZERO_OFF"], h["SIGNINT"]) == (1e-6, 127.5, 0)
            assert f["SUBINT"]._data_offset == TABLE
            assert STRIDE - BLOCK*SAMPLE == META
            t = a["STT_SMJD"] + a["STT_OFFS"]
            assert abs(t - 49591.0000415 - min(i, 9)*NROW*BLOCK/1e6) < 1e-8
    cols, freq, w, off, scl = rowmeta(i, 0)
    valid = (w > 0) & np.all(np.isfinite(scl) & (scl != 0) & np.isfinite(off), axis=0)
    assert np.all(valid[214:218])
    print(i, f"{t:.7f}", "exclude" if i == 10 else "usable timing", valid.sum(),
          hashlib.sha256(data).hexdigest())


if __name__ == "__main__":
    for idx in range(11):
        audit(idx)
