"""Re-use the detector project's apertures with the NEOWISE bit mask."""
import sys
import gzip
from hashlib import sha256
import numpy as np
import pandas as pd
from astropy.io import fits
from astropy.wcs import WCS
from download import ROOT, PROJECT, CACHE, frames

sys.dont_write_bytecode = True
sys.path.insert(0,str(PROJECT / "resolve/detector"))
from extract import extract, RADII, TARGET, BAD
from missing import correction, stamps

VETO = 1504706175 | (1 << 26)


def reader(r):
    prefix = f"{r.scan_id}{r.frame_num:03d}-w2"
    data, h = fits.getdata(CACHE / (prefix+"-int-1b.fits"),header=True,memmap=False)
    mask = fits.getdata(CACHE / (prefix+"-msk-1b.fits.gz"),memmap=False).astype("int64")
    assert h["SCAN"] == r.scan_id and h["BAND"] == 2 and h["FRNUM"] == r.frame_num
    assert abs(h["MJD_OBS"] - r.mjd) < 1e-8 and data.shape == mask.shape
    # Preserve saturation bits. Encode any additional NEOWISE-only veto as bit 1.
    bits = mask & VETO
    flags = (bits & BAD) | ((bits != 0).astype("int64") << 1)
    return data, flags, WCS(h)


def save(d,name):
    text = d.to_csv(index=False,float_format="%.13g").encode()
    (ROOT / name).write_bytes(gzip.compress(text,mtime=0))


def main():
    for image in pd.read_csv(ROOT / "images.csv").itertuples():
        assert sha256((CACHE / image.name).read_bytes()).hexdigest() == image.sha256
    field = pd.read_csv(PROJECT / "wings/stars.csv")
    field = field[field.cal2 | field.test2 | (field.designation == TARGET)].copy()
    field["role"] = np.select([field.cal2,field.test2],["cal","test"],default="target")
    f = frames()[0]
    d = pd.concat([extract(r, field, reader) for r in f.itertuples()],ignore_index=True)
    d["run"] = "neo"
    stack = stamps(d, f, reader)
    checks = []
    for r in RADII:
        results = correction(d,stack,r,"neo",checks)
        for label,values in zip(["corrected","unit","loss"],results):
            d[f"{label}{r}"] = values
    defects = pd.DataFrame(checks)
    print(defects.groupby("radius").error.agg(["size", lambda x: abs(x).quantile(.9)]))
    print(d.groupby("role").count().filter(regex="corrected|^sum"))
    print(d[d.role=="target"][["index","saturated","x","y","sum2.0","sum3.5",
                                  "corrected2.0","corrected3.5","loss3.5"]].to_string(index=False))
    save(d,"photometry.csv.gz")
    save(defects,"defects.csv.gz")
    # Keep compact target stamps for independent offline flux checks.
    dx,dy,z,bad,sat = stack
    target = d.role.values == "target"
    y,x = np.mgrid[-6:7,-6:7]
    n = len(x.ravel())
    out = pd.DataFrame(dict(index=np.repeat(d["index"].values[target],n),
                            dx=dx[target].ravel(),dy=dy[target].ravel(),
                            value=z[target].ravel(),bad=bad[target].ravel(),sat=sat[target].ravel()))
    # Retain exact native mask integers, including any non-fatal bits.
    native = []
    for frame in f.itertuples():
        key = f"{frame.scan_id}{frame.frame_num:03d}-w2-msk-1b.fits.gz"
        flags = fits.getdata(CACHE / key,memmap=False)
        row = d[target & (d["index"].values == frame.Index)].iloc[0]
        native.extend(flags[round(row.y)+y,round(row.x)+x].ravel())
    out["mask"] = native
    np.testing.assert_array_equal(out.bad, ((out["mask"].values & VETO)!=0) | ~np.isfinite(out.value))
    save(out, "stamps.csv.gz")


if __name__ == "__main__":
    main()
