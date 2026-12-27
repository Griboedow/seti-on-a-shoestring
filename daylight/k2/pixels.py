"""Measure the prespecified aperture changes on the original C17 target pixels."""

import gzip
import io
import time
from hashlib import sha256

import numpy as np
import pandas as pd
import requests
from acquire import ROOT, SCR, URL, file
from astropy.io import fits
from scipy.ndimage import binary_dilation

EPIC = 212464553
KEY = "target_pixel_files/c17/212400000/64000/ktwo212464553-c17_lpd-targ.fits.gz"
BASE = "https://mast.stsci.edu/api/v0.1/Download/file?uri=mast:K2/url/missions/k2/"
ALTERNATE = "https://archive.stsci.edu/missions/k2/"


def retrieve():
    cache = SCR / "pixels.fits.gz"
    if not cache.exists():
        for prefix in [URL, BASE, ALTERNATE, URL, BASE, URL]:
            try:
                r = requests.get(prefix + KEY, timeout=(12, 45))
                print(prefix, r.status_code, len(r.content), flush=True)
                r.raise_for_status()
                if not gzip.decompress(r.content).startswith(b"SIMPLE"):
                    raise ValueError("Expected a FITS target pixel file")
                cache.write_bytes(r.content)
                break
            except (OSError, EOFError, ValueError) as exc:
                print(str(exc)[:96], flush=True)
                time.sleep(35)
    return cache.read_bytes()


START = 3360.25


def run():
    data = retrieve()
    digest = sha256(data).hexdigest()
    assert digest == "47b7d3c308fcf642b2be906acfe2effb2320e753a9bd08173702321ea307efbc"
    with fits.open(io.BytesIO(gzip.decompress(data)), memmap=False) as ff:
        assert ff[0].header["KEPLERID"] == EPIC and ff[1].header["BJDREFI"] == 2454833
        tpf = ff[1].data
        masks = ff[2].data
        with np.load(file(EPIC)) as lc:
            assert np.array_equal(lc["cad"], tpf["CADENCENO"])
            t = lc["time"]
            good = (lc["quality"] == 0) & np.isfinite(t) & (lc["sap"] > 0) & (lc["pdc"] > 0)
            q = good & (t >= START - 3) & (t < START + 5)
            sap = lc["sap"][q].astype(float)
            pdc = lc["pdc"][q].astype(float)
            cad = lc["cad"][q]
            tt = t[q]
        frames = tpf["FLUX"][q].astype("float32")
        assert np.all(np.isfinite(frames))
        np.savez_compressed(
            ROOT / "event.npz",
            frames=frames,
            sap=sap,
            pdc=pdc,
            cad=cad,
            time=tt,
            mask=masks,
            pos_x=tpf["POS_CORR1"][q],
            pos_y=tpf["POS_CORR2"][q],
            sha256=digest,
        )
    idx = np.floor((tt - START + 3) * 4).astype(int)
    original = masks & 2 > 0
    profiles = {"SAP": sap, "PDCSAP": pdc}
    areas = {}
    for expand in [0, 1, 2]:
        selected = (
            original
            if not expand
            else binary_dilation(original, np.ones((3, 3)), iterations=expand)
        )
        selected &= masks > 0
        key = "pixels_" + str(expand)
        profiles[key] = frames[:, selected].astype(float).sum(axis=1)
        areas[key] = int(selected.sum())
    profiles["ring"] = profiles["pixels_2"] - profiles["pixels_0"]
    areas["ring"] = areas["pixels_2"] - areas["pixels_0"]
    binned = pd.DataFrame(profiles).groupby(idx).median()
    binned = binned.reindex(range(32))
    binned.loc[np.bincount(idx, minlength=32) < 6] = np.nan
    rows = []
    for col in binned:
        v = binned[col]
        left, inside, right = v[:12].median(), v[12:20].median(), v[20:].median()
        baseline = min(left, right)
        rows.append(
            {
                "source": col,
                "n": areas.get(col),
                "left": left,
                "right": right,
                "inside": inside,
                "loss": 1 - inside / baseline,
                "delta": inside - baseline,
            }
        )
    # For the signed map use additive rates weighted equally across the
    # two comparison intervals. The locked scalar test above uses medians.
    avg = [
        frames[select].astype(float).mean(axis=0)
        for select in (idx < 12, (idx >= 12) & (idx < 20), idx >= 20)
    ]
    diff = avg[1] - 0.5 * (avg[0] + avg[2])
    signed = pd.DataFrame(
        {
            "row": np.indices(diff.shape)[0].ravel(),
            "column": np.indices(diff.shape)[1].ravel(),
            "mission": original.ravel(),
            "expanded": selected.ravel(),
            "before": avg[0].ravel(),
            "inside": avg[1].ravel(),
            "after": avg[2].ravel(),
            "change": diff.ravel(),
        }
    )
    signed.to_csv(ROOT / "map.csv", index=False)
    print(
        "signed flux changes",
        diff[original].sum(),
        diff[selected & ~original].sum(),
        diff[selected].sum(),
    )
    d = pd.DataFrame(rows)
    d.to_csv(ROOT / "apertures.csv", index=False)
    print(d.round(5).to_string(index=False))
    print("cadences", len(sap), "max absolute SAP mismatch", abs(sap - profiles["pixels_0"]).max())
    binned.insert(0, "start", START - 3 + np.arange(32) * 0.25)
    binned.to_csv(ROOT / "profile.csv", index=False)


if __name__ == "__main__":
    run()
