"""Read folded PSRFITS in the public MeerKAT and Lovell archives."""

import sys
import zipfile
from io import BytesIO
from pathlib import Path

import numpy as np
from astropy.io import fits

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from fetch import CACHE, source

ARCHIVES = {
    "TPA": (
        7272361,
        "ar_files.zip",
        "cb9593b1e1c80941dec1ecb33be3d1e722c510653e4f97bfe1e3faecd3cccfb8",
    ),
    "Lovell": (
        10595270,
        "J1810_archives.zip",
        "04050f8975dd13f42b5f951e3bb051a69fef5eabb7a84b588d4d7f7e00c8ebfc",
    ),
}


def profile(data):
    with fits.open(BytesIO(data), memmap=False) as x:
        group = x["SUBINT"]
        c, n = group.header["NCHAN"], group.header["NBIN"]
        assert len(group.data) == 1 and group.header["POL_TYPE"] == "IQUV"
        d = group.data[0]
        w = np.atleast_1d(d["DAT_WTS"])
        freq = np.atleast_1d(d["DAT_FREQ"])
        v = d["DATA"].reshape(4, c, n).astype(float)
        v *= d["DAT_SCL"].reshape(4, c, 1)
        v += d["DAT_OFFS"].reshape(4, c, 1)
        ok = (
            (w > 0)
            & np.isfinite(w)
            & (freq > 0)
            & np.isfinite(freq)
            & np.isfinite(v).all(axis=(0, 2))
        )
        return x[0].header["SRC_NAME"], v.transpose(1, 2, 0), freq, ok


def extract(archive):
    path = source(*ARCHIVES[archive])
    names = []
    targets = []
    raw = []
    frequencies = []
    usable = []
    with zipfile.ZipFile(path) as z:
        for index, name in enumerate(sorted(z.namelist())):
            if name.startswith("__MACOSX/") or name.endswith("/"):
                continue
            star, values, freq, ok = profile(z.read(name))
            names.append(Path(name).name)
            targets.append(star)
            raw.append(values)
            frequencies.append(freq)
            usable.append(ok)
            if index % 250 == 0:
                print(archive, index, flush=True)
    print(
        archive,
        len(targets),
        len(set(targets)),
        np.unique([s.shape for s in raw], axis=0),
    )
    np.savez(
        CACHE / f"winding_{archive}.npz",
        raw=raw,
        freq=frequencies,
        good=usable,
        star=targets,
        name=names,
    )


def load(archive):
    file = CACHE / f"winding_{archive}.npz"
    if not file.exists():
        extract(archive)
    with np.load(file) as data:
        return {key: data[key] for key in data.files}


def centered(raw, good):
    y = raw - np.median(raw, axis=1, keepdims=True)
    noise = 1.4826 * np.median(np.abs(y), axis=1)
    ok = good & np.isfinite(noise).all(axis=1) & (noise > 0).all(axis=1)
    y[~ok] = 0.0
    noise[~ok] = np.inf
    return y, noise


def normalize(y, noise):
    i = y[:, :, 0]
    p = np.linalg.norm(y[:, :, 1:], axis=-1)
    sigma = noise[:, 1:].max(axis=1)[:, None]
    ok = (i >= 6 * noise[:, 0, None]) & (p >= 5 * sigma) & (p <= 1.35 * i + 2 * sigma)
    u = np.divide(
        y[:, :, 1:],
        p[..., None],
        out=np.zeros_like(y[:, :, 1:]),
        where=(p > 0)[..., None],
    )
    return np.ascontiguousarray(u), np.ascontiguousarray(ok)


if __name__ == "__main__":
    for key in ARCHIVES:
        extract(key)
