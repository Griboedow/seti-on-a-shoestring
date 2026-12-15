"""Fixed short-record features, branch calibration and training-only selection."""
import argparse

import numpy as np
import pandas as pd
from scipy.signal import hilbert

import archive as ar

CHANNELS = ("mean", "scale", "bin")
JOINT = ("lock", "periodic")
N = 1024


def phase_stat(centered):
    z = hilbert(centered, axis=1)[:, 64:-64]
    u = z / np.maximum(np.abs(z), 1e-14)
    pair = np.abs((u * np.roll(u.conj(), 1, axis=2)).mean(axis=1))
    return np.median(pair, axis=1)


def compute(rows):
    x = rows.reshape(-1, N, 3)
    y = x - x.mean(axis=1, keepdims=True)
    spec = np.abs(np.fft.rfft(y * np.hanning(N)[None, :, None], axis=1))
    k = 1 + spec[:, 1:].argmax(axis=1)
    tone = np.cos(2 * np.pi * np.arange(N)[None, :, None] * k[:, None, :] / N)
    return dict(mean=x.mean(axis=1), scale=x.std(axis=1), bin=k,
                lock=phase_stat(y), periodic=phase_stat(tone))


def save(name, table):
    dest = ar.HERE / f"{name}.csv"
    if not dest.exists():
        table.to_csv(dest, index=False, float_format="%.12g", lineterminator="\n")
    pd.testing.assert_frame_equal(table, pd.read_csv(dest), check_dtype=False,
                                  check_exact=False, atol=1e-10, rtol=1e-10)


def selection(fetch=False):
    ar.record("acquisition.json", {p: ar.file_hash(ar.HERE / p)
                                    for p in ["protocol.md", "archive.py"]})
    ar.obtain(70, 2, ar.COARSE, fetch)
    scan = []
    for i in ar.COARSE:
        up, down = [float(np.median(compute(ar.array(70, 2, j)[:, :3])["lock"]))
                    for j in (i, 203 - i)]
        scan.append(dict(setting=i, up=up, down=down, gap=down-up))
    save("coarse", pd.DataFrame(scan))
    choice = max(scan[1:-1], key=lambda row: row["gap"])["setting"]
    ar.record("selection.json", dict(center=choice, features_sha256=ar.file_hash(ar.HERE / "features.py"),
                                     scan_sha256=ar.file_hash(ar.HERE / "coarse.csv")))
    return choice


def rules(r, center):
    out = {}
    for branch in [0, 1]:
        files = [ar.array(r, 2, 203-i if branch else i)[:, :3]
                 for i in range(center-2, center+3)]
        data = compute(np.vstack(files))
        out[branch] = {key: float(np.median(x)) for key, x in data.items()}
    return {key: dict(up=out[0][key], down=out[1][key],
                      cutoff=(out[0][key]+out[1][key])/2,
                      sign=int(np.sign(out[1][key]-out[0][key]))) for key in CHANNELS+JOINT}


def prediction(data, rule):
    return (data - rule["cutoff"]) * rule["sign"] > 0


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--fetch", action="store_true")
    center = selection(parser.parse_args().fetch)
    print("Fixed R70 center", center)
