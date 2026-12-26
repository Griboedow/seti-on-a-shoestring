"""Read only the numeric pulse blocks in Lee et al.'s two PTUSE text files."""

import sys
from itertools import islice
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from fetch import source

FILES = {
    "UHF": (289, "2dfa7ad320945e94bd5da1dadb7c068fe9af213a03980aa09fb7ce63619c93d6"),
    "S": (263, "6850a046b783b3b6021abde362da67178910dab1391d8aca7640274e9fb1e42a"),
}


def profile(band):
    center, digest = FILES[band]
    file = source(14043008, band + "-band_PTUSE_MKT.dat", digest)
    size = 1024 * (512 + 1) + 1
    with file.open("rb") as raw:
        lines = list(islice(raw, size))
    header = [line for line in lines if line.startswith(b"# MJD")]
    assert len(header) == 1024
    freq = np.array([float(line.split(b"Freq:")[1].split()[0]) for line in header])
    width = np.array([float(line.split(b"BW:")[1]) for line in header])
    values = np.loadtxt(lines, usecols=(1, 2, 3, 6)).reshape(1024, 512, 4)
    assert np.all(values[:, :, 0] == np.arange(1024)[:, None])
    assert np.all(values[:, :, 1] == np.arange(512))
    return center, freq, width, values[:, :, 2:]


def local_median(index, y, radius):
    return np.array([np.median(y[abs(k - index) <= radius], axis=0) for k in index])


def reduce(band):
    center, freq, width, raw = profile(band)
    median = np.median(raw, axis=1)
    sigma = 1.4826 * np.median(abs(raw - median[:, None, :]), axis=1)
    valid = np.isfinite(raw).all(axis=(1, 2)) & (sigma > 0).all(axis=1)
    index = np.flatnonzero(valid)
    local = local_median(index, sigma[index], 20)
    keep = ((sigma[index] >= local / 3) & (sigma[index] <= 3 * local)).all(axis=1)
    index = index[keep]
    assert len(index) >= 256
    on = raw[index, center - 16 : center + 16]
    left = raw[index, center - 144 : center - 112].mean(axis=1)
    right = raw[index, center + 112 : center + 144].mean(axis=1)
    baseline = (left + right) / 2
    excess = on.mean(axis=1) - baseline
    first = on[:, :16, 1].mean(axis=1) - baseline[:, 1]
    last = on[:, 16:, 1].mean(axis=1) - baseline[:, 1]
    blank = right[:, 1] - left[:, 1]
    envelope = np.maximum(0, local_median(index, excess[:, 0], 10))
    return {
        "index": index,
        "freq": freq[index],
        "width": width[index],
        "i": excess[:, 0],
        "v": excess[:, 1],
        "first": first,
        "last": last,
        "blank": blank,
        "sigma_i": sigma[index, 0],
        "sigma_v": sigma[index, 1],
        "env": envelope,
    }


def load(band):
    data = HERE / f"{band}.npz"
    if not data.exists():
        np.savez_compressed(data, **reduce(band))
    with np.load(data) as d:
        return {k: d[k] for k in d.files}


if __name__ == "__main__":
    for name in FILES:
        np.savez_compressed(HERE / f"{name}.npz", **reduce(name))
