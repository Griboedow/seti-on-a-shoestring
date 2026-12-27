"""Translate the K2 train into S91. Run with --check to compare saved outputs."""
import argparse
import hashlib
from pathlib import Path
import re
import warnings

from astropy.io import fits
import numpy as np
import pandas as pd
import requests

ROOT = Path(__file__).resolve().parent
CACHE = ROOT / "scratch"
URL = ("https://mast.stsci.edu/api/v0.1/Download/file/?uri=mast:HLSP/qlp/"
       "s0091/0000/0000/7065/2803/hlsp_qlp_tess_ffi_s0091-0000000070652803_tess_v01_llc.fits")
SHA = "0863ab39be9d600886beb68e03744df0c35e09318abdd124bbcebdb9ce8433ca"
FEATURE = 3778.5485
DT = 200 / 86400
K2 = pd.read_csv(ROOT / "../../smear/events.csv")
B = K2.bkjd.to_numpy()
W = K2.duration_hours.to_numpy() / 24
D = K2.depth_ppm.to_numpy()


def archive():
    """Report current footprints separately from the frozen experiment."""
    sky = dict(ra=234.27555, dec=-19.143)
    sectors = requests.get("https://mast.stsci.edu/tesscut/api/v0.1/sector",
                           params=sky, timeout=60)
    sectors.raise_for_status()
    print(sectors.json())
    visits = requests.get("https://cheops-webapp-pg.obsuksprd2.unige.ch/search",
                          params=dict(limit=1000, filters='{"pos": {"ra": 234.27555, '
                                      '"dec": -19.143, "radius": 0.01}}', sort='{}'),
                          timeout=60)
    visits.raise_for_status()
    keys = sorted(set(re.findall(rb"CH_PR\d+_TG\d+_V\d+", visits.content)))
    print(len(keys), "CHEOPS keys", len(set(x[:-6] for x in keys)), "visits")
    print(" ".join(x.decode() for x in keys))


def load():
    path = CACHE / "qlp"
    if not path.exists():
        response = requests.get(URL, timeout=90)
        response.raise_for_status()
        assert hashlib.sha256(response.content).hexdigest() == SHA
        CACHE.mkdir(exist_ok=True)
        path.write_bytes(response.content)
    assert hashlib.sha256(path.read_bytes()).hexdigest() == SHA
    with fits.open(path) as h:
        assert int(h[0].header["TICID"]) == 70652803
        a = h[1].data
        data = np.column_stack([a[k] for k in ("TIME", "DET_FLUX", "SAP_FLUX")])
        data = data[a["QUALITY"] == 0]
    assert np.isfinite(data).all() and (np.diff(data[:, 0]) > 0).all()
    return data[:, 0], (data[:, 1:] / np.median(data[:, 1:], axis=0) - 1) * 1e6


def depth(t, flux, center, width, mask_anchor=None, event=None):
    """One event in parallel at many placements. Last column is unit injection."""
    center = center[:, None]
    # Extract the possible window plus one extra sample on each side.
    start = t.searchsorted(center - 1.75 * width) - 1
    idx = start + np.arange(int(np.ceil(3.5 * width / DT)) + 4)
    assert np.all(t.searchsorted(center + 1.75 * width) <= idx[:, -1:])
    x = t[idx.clip(0, len(t) - 1)]
    ok = (idx >= 0) & (idx < len(t))
    rel = x - center
    injected = np.zeros_like(x)
    if event is not None:
        ok &= (abs(x - FEATURE) > .15) & (abs(x - mask_anchor[:, None]) > .15)
        nearby = abs(B - B[event]) <= 1.75 * width + (W + DT) / 2
        for j in np.flatnonzero(nearby):
            delta = abs(rel - (B[j] - B[event]))
            if j != event:
                ok &= delta > W[j] / 2  # K2 boxes are mutually disjoint
            # The anchor is deliberately omitted from the injected train.
            fraction = np.clip(.5 + (W[j] / 2 - delta) / DT, 0, 1)
            companion = abs(center + B[j] - B[event] - mask_anchor[:, None]) > 1e-8
            injected -= D[j] * fraction * companion

    def mean(low, high):
        inside = ok & (rel >= low * width) & (rel < high * width)
        row, col = np.where(inside)
        n = inside.sum(axis=1)
        features = [rel[row, col], *flux[idx[row, col]].T, injected[row, col]]
        values = np.stack([np.bincount(row, v, minlength=len(n)) for v in features])
        return values / np.maximum(n, 1), n >= .5 * width / DT

    left, good_l = mean(-1.75, -.75)
    mid, good_m = mean(-.5, .5)
    right, good_r = mean(.75, 1.75)
    good = good_l & good_m & good_r
    with np.errstate(divide="ignore", invalid="ignore"):
        fraction = (mid[0] - left[0]) / (right[0] - left[0])
        result = left[1:] + (right[1:] - left[1:]) * fraction - mid[1:]
    result[:, ~good] = np.nan
    return result.T


def measure(t, flux, anchors):
    centers = anchors[:, None, None] - B[None, :, None] + B[None, None, :]
    out = np.full(centers.shape + (3,), np.nan)
    for j in range(len(B)):
        here = centers[:, :, j]
        i, k = np.where((here >= t[0]) & (here <= t[-1]) &
                        (np.arange(len(B)) != j))
        out[i, k, j] = depth(t, flux, here[i, k], W[j], anchors[i], j)
    return out


def evaluate(t, flux):
    valid = t[abs(t - FEATURE) > .15]
    anchors = np.r_[FEATURE, valid[np.linspace(0, len(valid)-1, 512).round().astype(int)]]
    print(len(t), "cadences", t[[0, -1]], "exposure days", len(t) * DT)
    print("Anchor DET and SAP (ppm)", depth(t, flux, anchors[:1], 2.2/24)[0, :2])
    measurements = measure(t, flux, anchors)
    counts = np.isfinite(measurements[..., 0]).sum(axis=-1)
    actual = pd.DataFrame(dict(anchor_event=K2.event, companions=counts[0]))
    nulls = pd.DataFrame(dict(btjd=anchors, eligible=(counts >= 4).sum(axis=1)))
    i, j = np.where(np.isfinite(measurements[0, ..., 0]))
    details = pd.DataFrame(dict(anchor=i+1, companion=j+1, btjd=FEATURE+B[j]-B[i],
                                det_ppm=measurements[0, i, j, 0],
                                sap_ppm=measurements[0, i, j, 1],
                                injection_ppm=measurements[0, i, j, 2]))
    sensitivity = []
    for channel, label in enumerate(["det", "sap"]):
        def score(scale):
            ratios = (measurements[..., channel] + scale * measurements[..., 2]) / D
            with warnings.catch_warnings():
                warnings.filterwarnings("ignore", message="All-NaN slice encountered")
                med = np.nanmedian(ratios, axis=2)
            return np.where(counts >= 4, med, np.nan)

        raw = score(0)
        actual[label] = raw[0]
        for sign, name in [(1, "dip"), (-1, "brightening")]:
            maximum = np.nanmax(sign * raw, axis=1)
            assert np.isfinite(maximum).all()
            nulls[label + "_" + name] = maximum
            cut = max(.5, np.quantile(maximum[1:], .99))
            print(label, name, "best anchor", np.nanargmax(sign * raw[0])+1,
                  "score", maximum[0], "cut", cut, "controls >=",
                  np.count_nonzero(maximum[1:] >= maximum[0]))
            if sign < 0:
                continue
            for scale in [0, 1, 2, 5]:
                scores = score(scale)
                for location, subset in [("actual", scores[:1]), ("shifted", scores[1:])]:
                    sensitivity.append((label, location, scale, cut, np.sum(subset > cut),
                                        np.isfinite(subset).sum()))
    recover = pd.DataFrame(sensitivity, columns=["flux", "location", "scale", "cut",
                                                 "recovered", "eligible"])
    print(actual.to_string(index=False), recover.to_string(index=False), sep="\n")
    return dict(anchors=actual, companions=details, controls=nulls, sensitivity=recover)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    parser.add_argument("--archive", action="store_true")
    args = parser.parse_args()
    if args.archive:
        archive()
    for name, result in evaluate(*load()).items():
        file = ROOT / (name + ".csv")
        if args.check:
            pd.testing.assert_frame_equal(pd.read_csv(file), result, atol=1e-7, rtol=1e-9)
        else:
            result.to_csv(file, index=False, float_format="%.9f")
