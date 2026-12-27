"""Localize the specific, already-scored reserved conjunctions, including low scores."""

import io
import sys
import zipfile

import numpy as np
import pandas as pd
from astropy.io import fits
from download import ROOT, path


def collect(r, m, g):
    with zipfile.ZipFile(path(r)) as z, fits.open(io.BytesIO(z.read(m.product)), memmap=False) as h:
        a = h[1].data
        idx = g["index"].to_numpy()
        assert (a["QUALITY"][idx] == 0).all()
        return a["FLUX"][idx].astype("f4")


def run(expand):
    curves = pd.read_csv(ROOT / "test.csv.gz")
    records = pd.read_csv(ROOT / "test_files.csv")
    fit = pd.read_csv(ROOT / "locked.csv")
    events = pd.read_csv(ROOT / "conjunctions.csv")
    pixels = {}
    if not expand:
        with np.load(ROOT / "pixels.npz", allow_pickle=False) as d:
            pixels = dict(d)
    score = []
    for j, r in enumerate(events[events.sign == 1].itertuples()):
        width = fit.loc[(fit.tic == r.tic) & (fit.sign == 1), "width"].iloc[0]
        m = next(records[(records.tic == r.tic) & (records.sector == r.sector)].itertuples())
        g = curves[(curves.tic == r.tic) & (curves.sector == r.sector)]
        dt = (g.bjd - r.predicted).abs()
        use = (dt <= width * 0.5) | ((dt >= 1.5 * width) & (dt <= 3 * width))
        t = g[use]
        key = str(j)
        if expand:
            pixels[key] = collect(r, m, t)
        f = pixels[key].astype(float)
        assert len(t) == len(f)
        v, u = np.indices((13, 13))
        x, y = u - m.x, v - m.y
        radial = np.hypot(x, y)
        test = abs(t.bjd - r.predicted).to_numpy() <= width / 2
        fields = (radial > 3) & (radial <= 5.8) & np.isfinite(f).all(axis=0)
        ref = np.median(f[~test], axis=0)
        loss = ref - np.mean(f[test], axis=0)
        z = np.stack([np.ones_like(x), x, y], axis=-1)
        loss -= z @ np.linalg.lstsq(z[fields], loss[fields], rcond=None)[0]
        wt = np.where(radial <= 2.4, np.maximum(loss, 0), 0)
        distance = np.hypot((wt * x).sum(), (wt * y).sum()) / wt.sum() if wt.sum() > 0 else np.nan
        score.append(
            {
                "tic": r.tic,
                "sector": r.sector,
                "cycle": r.cycle,
                "inside": test.sum(),
                "outside": (~test).sum(),
                "rate": loss[radial <= 2].sum(),
                "offset": distance,
                "supported": r.support,
            }
        )
    q = pd.DataFrame(score)
    q.to_csv(ROOT / "imaging.csv", index=False, float_format="%.12g")
    if expand:
        np.savez_compressed(ROOT / "pixels.npz", **pixels)
    print(q.round(3).to_string(index=False))


if __name__ == "__main__":
    run("--extract" in sys.argv)
