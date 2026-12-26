"""Small image sections of the three closest LoTSS DR3 fields."""
import hashlib
import io
import time
import warnings

from astropy.io import fits
from astropy.wcs import WCS, FITSFixedWarning
import numpy as np
import pandas as pd
import requests

from measure import LOC
from retrieve import ROOT, SCRATCH

POINTINGS = {"P089+59": .969, "P094+59": 1.059, "P091+62": 1.006}
BASE = "https://lofar-surveys.org/"
MOSAIC = BASE + "dr3-cutout.fits?pos=91.376%2060.818&size=28"


def read(url, start=None, end=None):
    hdr = {} if start is None else {"Range": f"bytes={start}-{end}"}
    for tries in range(3):
        try:
            with requests.get(url, headers=hdr, stream=True, timeout=100) as response:
                response.raise_for_status()
                if response.status_code == 202:
                    raise RuntimeError(f"Archive staging {url}. Retry after the file becomes available.")
                if hdr and response.status_code != 206:
                    raise ValueError(f"server did not allow range {start}..{end}")
                if hdr:
                    assert response.headers["Content-Range"].startswith(f"bytes {start}-{end}/")
                return response.content
        except requests.RequestException:
            if tries > 1:
                raise
            time.sleep(5)


def cutout(url):
    first = read(url, 0, 28799)
    stream = io.BytesIO(first)
    h = fits.Header.fromfile(stream)
    assert h["BITPIX"] == -32 and h["NAXIS3"] == h["NAXIS4"] == 1
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", FITSFixedWarning)
        x, y = WCS(h).celestial.world_to_pixel(LOC)
    radius = 520
    i, j = int(round(float(x)))-radius, int(round(float(y)))-radius
    n = 2*radius+1
    assert min(i, j) > 0 and max(i+n, j+n) <= h["NAXIS1"]
    # HTTP range over contiguous rows. Only the square cutout is cached.
    stride = 4*h["NAXIS1"]
    start = stream.tell()+stride*j
    rows = []
    for row in range(0, n, 200):
        body = read(url, start + row*stride, start + min(row+200, n)*stride - 1)
        strip = np.frombuffer(body, dtype=">f4").reshape(-1, h["NAXIS1"])
        rows.append(strip[:, i:i+n].copy())
    h["CRPIX1"] -= i
    h["CRPIX2"] -= j
    return fits.PrimaryHDU(np.concatenate(rows).reshape(1, 1, n, n), header=h)


def run():
    SCRATCH.mkdir(exist_ok=True)
    records = []
    for name in [*POINTINGS, "mosaic"]:
        path = SCRATCH/f"{name}.fits"
        url = MOSAIC if name == "mosaic" else (
            BASE + f"public/DR3/fields/{name}/image_full_ampphase_di_m.NS.int.restored.fits")
        if not path.exists():
            if name == "mosaic":
                fits.open(io.BytesIO(read(url)))[0].writeto(path)
            else:
                cutout(url).writeto(path)
        # Compare floating-point pixels, independent of server creation date.
        image, header = fits.getdata(path, header=True)
        digest = hashlib.sha256(image.astype(">f4").tobytes()).hexdigest()
        records.append(dict(name=name, url=url, scale=POINTINGS.get(name, 1.0),
                            nx=header["NAXIS1"], ny=header["NAXIS2"], pixels_sha256=digest))
        print(records[-1], flush=True)
    table = ROOT / "lotss.csv"
    new = pd.DataFrame(records)
    if table.exists():
        pd.testing.assert_frame_equal(pd.read_csv(table), new)
    else:
        new.to_csv(table, index=False)


if __name__ == "__main__":
    run()
