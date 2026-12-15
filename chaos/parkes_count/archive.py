"""Download two fixed Parkes SEARCH files and verify their metadata offline."""
import argparse
import base64
import hashlib
from pathlib import Path
import time

from astropy.io import fits
import numpy as np
import requests


ROOT = Path(__file__).resolve().parent
SCRATCH = ROOT / "scratch"
URL = "https://data.csiro.au/dap/ws/v2/collections/41535/downloadfile?fileName=raw/"
FILES = ("t190925_020311.sf", "t190925_020311_1.sf")
PATHS = tuple(SCRATCH / name for name in FILES)
SIZE = (1_871_179_200, 355_893_120)
MD5 = ("VmSmedrFzZZF0NIkdpm71w==", "7gJ6UALVDRlQ/h6nk6CkrQ==")
SHA256 = ("1d614b5baeaa274b14edfd8920534f49dce14454524cb0a912faef85acc292b1",
          "57a58bfc735a2e4dcc9586ffb066adaa8b6fd5569d46d9e3f5623d7aadb94afd")
CHUNK = 64 * 1024**2
RATE = 24 * 1024**2
NROW = (6867, 1306)
TABLE, STRIDE, META = 28800, 272484, 10340
BLOCK, NCHAN, DT = 2048, 512, 64e-6
ROW_TIME = BLOCK * DT
START = (7410.000000265427, 8310.071423929185)
OFFSETS = {"TSUBINT": 8, "OFFS_SUB": 16, "AUX_DM": 84, "DAT_FREQ": 100,
           "DAT_WTS": 4196, "DAT_OFFS": 6244, "DAT_SCL": 8292, "DATA": META}


def check(ok, what):
    if not ok:
        raise ValueError(what)


def integrity(i, path):
    check(path.stat().st_size == SIZE[i], f"Wrong size for {path.name}")
    md5 = hashlib.md5(usedforsecurity=False)
    sha = hashlib.sha256()
    with path.open("rb") as stream:
        for buf in iter(lambda: stream.read(4 * 1024**2), b""):
            sha.update(buf)
            md5.update(buf)
    check(md5.digest() == base64.b64decode(MD5[i]), f"Archive MD5 mismatch for {path.name}")
    check(sha.hexdigest() == SHA256[i], f"SHA-256 mismatch for {path.name}")
    return sha.hexdigest()


def acquire(i, session):
    """One range at a time, retaining the validated prefix across restarts."""
    dest = PATHS[i]
    if dest.exists():
        return
    temp = dest.with_suffix(".sf.part")
    start = temp.stat().st_size if temp.exists() else 0
    check(start <= SIZE[i], "Oversized partial file")
    canonical = URL + dest.name
    url = canonical
    while start < SIZE[i]:
        end = min(start + CHUNK, SIZE[i]) - 1
        headers = {"Range": f"bytes={start}-{end}", "Accept-Encoding": "identity"}
        for attempt in range(5):
            try:
                begin = time.monotonic()
                with session.get(url, headers=headers, stream=True, timeout=(20, 120)) as response:
                    response.raise_for_status()
                    h = response.headers
                    check(response.status_code == 206 and
                          h.get("Content-Range") == f"bytes {start}-{end}/{SIZE[i]}",
                          "Server returned an unexpected byte range")
                    check(h.get("x-amz-meta-md5chksum") == MD5[i], "Unexpected source checksum")
                    data = bytearray()
                    for block in response.iter_content(chunk_size=1024**2):
                        data.extend(block)
                        time.sleep(max(0, begin + len(data) / RATE - time.monotonic()))
                    if len(data) != end - start + 1:
                        raise requests.RequestException("Short archive range")
                    url = response.url
                break
            except requests.RequestException:
                if attempt == 4:
                    raise RuntimeError(f"Transfer failed at {dest.name} byte {start}") from None
                url = canonical
                time.sleep(3 * 2**attempt)
        with temp.open("ab") as output:
            output.write(data)
        start = end + 1
        print(f"{dest.name}  {start:,} / {SIZE[i]:,} bytes", flush=True)
        time.sleep(1)
    digest = integrity(i, temp)
    temp.rename(dest)
    print(f"{dest.name}  SHA-256 {digest}", flush=True)


def fetch():
    SCRATCH.mkdir(parents=True, exist_ok=True)
    with requests.Session() as session:
        for i in range(len(FILES)):
            acquire(i, session)


def rows(i):
    """Map numeric metadata and packed bytes without interpreting intensity."""
    fmt = [">f8", ">f8", ">f8", (">f8", NCHAN), (">f4", NCHAN),
           (">f4", NCHAN), (">f4", NCHAN), ("u1", STRIDE - META)]
    dtype = np.dtype(dict(names=list(OFFSETS), formats=fmt, offsets=list(OFFSETS.values()),
                          itemsize=STRIDE))
    return np.memmap(PATHS[i], dtype=dtype, offset=TABLE, mode="r", shape=NROW[i])


def metadata(i):
    with fits.open(PATHS[i], memmap=True) as hdus:
        primary = hdus[0].header
        hdu = hdus["SUBINT"]
        h = hdu.header
        expected = dict(FITSTYPE="PSRFITS", HDRVER="5.4", PROJID="PX500",
                        SRC_NAME="J0953+0755", BACKEND="PDFB4", OBS_MODE="SEARCH",
                        OBSFREQ=1369., OBSBW=256., OBSNCHAN=NCHAN, STT_IMJD=58751,
                        CHAN_DM=0.)
        for key, value in expected.items():
            check(primary[key] == value, f"Unexpected {key}")
        check(abs(primary["STT_SMJD"] + primary["STT_OFFS"] - START[i]) < 1e-10,
              "Unexpected scan epoch")
        history = hdus["HISTORY"].data
        check(len(history) == 1 and history["DEDISP"][0] == 0 and
              history["DDS_MTHD"][0] == "NONE" and history["DM"][0] == 0,
              "Unexpected dedispersion history")
        expected = dict(NAXIS1=STRIDE, NAXIS2=NROW[i], NSUBOFFS=sum(NROW[:i]),
                        TBIN=DT, NPOL=1, NBIN=1, POL_TYPE="AA+BB", NBITS=2,
                        NSBLK=BLOCK, NSTOT=BLOCK*NROW[i], NCHAN=NCHAN, CHAN_BW=-.5,
                        ZERO_OFF=1.5, SIGNINT=0, TFORM20="262144B", TDIM20="(512,1,512)")
        for key, value in expected.items():
            check(h[key] == value, f"Unexpected SUBINT {key}")
        check(hdu.fileinfo()["datLoc"] == TABLE and
              hdu.fileinfo()["datSpan"] + TABLE == SIZE[i], "Unexpected table bounds")
        check({k: hdu.columns.dtype.fields[k][1] for k in OFFSETS} == OFFSETS,
              "Unexpected field offsets")
    r = rows(i)
    check(np.all(r["TSUBINT"] == ROW_TIME), "Variable row duration")
    err = np.max(np.abs(r["OFFS_SUB"] - (np.arange(NROW[i]) + .5) * ROW_TIME))
    check(err < 1e-8, "Discontinuous row midpoints")
    check(np.all(r["DAT_FREQ"] == 1496.5 - .5*np.arange(NCHAN)), "Frequency mismatch")
    check(np.all(r["AUX_DM"] == 0), "Additional dispersion correction")
    check(np.all(r["DAT_WTS"] == 1), "Unexpected channel weights")
    off, scl = r["DAT_OFFS"], r["DAT_SCL"]
    check(np.isfinite(off).all() and np.isfinite(scl).all() and np.all(scl > 0),
          "Invalid row scales or offsets")
    fixed = np.all(scl == scl[0])
    changed = np.any(off[1:] != off[:-1], axis=1).sum()
    print(f"{FILES[i]}  rows={NROW[i]}, max timing error={err:.3g} s, "
          f"constant scale={fixed}, scale range={scl.min():.7g}..{scl.max():.7g}, "
          f"offset range={off.min():.7g}..{off.max():.7g}, offset changes={changed}")
    return scl[0].copy()


def verify():
    gap = START[1] - START[0] - ROW_TIME*NROW[0]
    check(abs(gap) < DT * .01, "Unexpected file boundary")
    scales = []
    for i, path in enumerate(PATHS):
        if not path.exists():
            raise FileNotFoundError(f"{path.name} missing. Run archive.py --fetch first.")
        digest = integrity(i, path)
        print(f"{path.name}  SHA-256 {digest}")
        scales.append(metadata(i))
    print(f"Seam error {gap * 1e6:.6f} us, first-row scales identical={np.array_equal(*scales)}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--fetch", action="store_true", help="Download missing files first")
    args = parser.parse_args()
    if args.fetch:
        fetch()
    verify()
