"""Receive small sections of the two IV images in the public SURF tar file."""
import hashlib
import io
import tarfile
import warnings

from astropy.io import fits
from astropy.wcs import WCS, FITSFixedWarning
import numpy as np
import pandas as pd

from lotss import read
from measure import LOC
from retrieve import ROOT, SCRATCH

URL = "https://repository.surf.nl/api/records/yrcx7-62h44/files/stokes_small.tar/content"
FILES = {879890: 6301240320, 2019829: 9451860480}


def cutout(obs, offset):
    header = read(URL, offset, offset+29299)
    tarinfo = tarfile.TarInfo.frombuf(header[:512], "utf-8", "strict")
    assert tarinfo.name == f"image_full_high_stokesV_L{obs}.dirty.corr.fits"
    stream = io.BytesIO(header[512:])
    h = fits.Header.fromfile(stream)
    assert h["BITPIX"] == -32 and h["NAXIS3"] == 2 and h["NAXIS4"] == 1
    assert h["CTYPE3"] == "STOKES" and h["CRVAL3"] == 1 and h["CDELT3"] == 3
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", FITSFixedWarning)
        x, y = WCS(h).celestial.world_to_pixel(LOC)
    # Include the positions of all three prior references.
    i, j = int(round(float(x)))-500, int(round(float(y)))-360
    n = 590
    stride = 4*h["NAXIS1"]
    planes = []
    for plane in range(2):
        start = offset + 512 + stream.tell() + stride*(j+plane*h["NAXIS2"])
        rows = []
        for row in range(0, n, 200):
            body = read(URL, start+row*stride, start+min(row+200, n)*stride-1)
            strip = np.frombuffer(body, dtype=">f4").reshape(-1, h["NAXIS1"])
            rows.append(strip[:, i:i+1001].copy())
        planes.append(np.concatenate(rows))
    h["CRPIX1"] -= i
    h["CRPIX2"] -= j
    return fits.PrimaryHDU(np.array([planes]), header=h)


def run():
    SCRATCH.mkdir(exist_ok=True)
    records = []
    for obs, offset in FILES.items():
        path = SCRATCH / f"L{obs}.fits"
        if not path.exists():
            cutout(obs, offset).writeto(path)
        pix = fits.getdata(path).astype(">f4")
        records.append(dict(obs=obs, tar_offset=offset, pixels_sha256=hashlib.sha256(pix.tobytes()).hexdigest()))
        print(records[-1], flush=True)
    new = pd.DataFrame(records)
    file = ROOT / "iv_images.csv"
    if file.exists():
        pd.testing.assert_frame_equal(pd.read_csv(file), new)
    else:
        new.to_csv(file, index=False)


if __name__ == "__main__":
    run()
