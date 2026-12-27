"""One-sided test for a clock near the start of sector 56."""

import numpy as np
import pandas as pd
from acquire import ROOT, SCR
from search import btjd, write, xyz
from space import extract, references


def one_sided(r, bins):
    base = bins[(bins.grid == "right") & (bins.k >= 4) & (bins.k < 44) & (bins.n >= 54)]
    core = bins[
        (bins.grid == "middle") & (bins.k >= -4) & (bins.k < 4) & (bins.n >= 54)
    ]
    baseline = base.flux.median()
    noise = max(
        1.4826 * (base.flux - baseline).abs().median(),
        np.median(np.r_[base.err, core.err]),
    )
    supported = len(base) >= 24 and len(core) >= 6 and baseline > 0
    err = noise * np.sqrt(np.pi / 2 * (1 / max(1, len(base)) + 1 / max(1, len(core))))
    rows = []
    for insert in [0.0, 0.10, 0.20]:
        threshold = insert or min(r.depth1, r.depth2)
        depth = 1 - (1 - insert) * core.flux / baseline
        loss = depth.median()
        z = loss * baseline / err
        dim = int((depth >= 0.25 * threshold).sum())
        back = int((depth <= 0.01).sum())
        hit = (
            supported and z >= 5 and loss >= 0.40 * threshold and dim >= 6 and not back
        )
        rows.append(
            {
                "insert": insert,
                "baseline": baseline,
                "reference": len(base),
                "core": len(core),
                "support": supported,
                "noise": noise,
                "loss": loss,
                "z": z,
                "low": dim,
                "returns": back,
                "passed": hit,
            }
        )
    return pd.DataFrame(rows)


def main():
    r = next(pd.read_csv(ROOT / "short_nominations.csv").itertuples(index=False))
    table = pd.read_csv(ROOT / "bins.csv")
    all_bins = table[table["rank"] == r.rank]
    expected = pd.read_csv(ROOT / "space.csv")
    expected = expected[expected["rank"] == r.rank].set_index("ap")
    assert expected.loc[0, "left"] < 4
    with np.load(SCR / f"m{r.rank}.npz") as raw:
        t, quality, flux, err = raw["time"], raw["quality"], raw["flux"], raw["error"]
        x, y = float(raw["x"]), float(raw["y"])
    assert np.all(np.diff(t) > 0)
    net, e, _, _ = extract(flux, err, x, y)
    _, peers = references(flux, err, quality, x, y)
    peers_table = pd.read_csv(ROOT / "peers.csv")
    visits = peers_table[peers_table["rank"] == 7].reset_index(drop=True).copy()
    visits["btjd"] = btjd(visits.hmjd.values, xyz(r.ra, r.dec))
    visits.index = visits.index + 1
    windows = []
    samples = []
    scores = []
    frames = []
    for a, (u, v, f, sigma) in enumerate([(x, y, net, e)] + peers):
        assert np.allclose([u, v], expected.loc[a, ["x", "y"]].to_numpy(dtype=float))
        fit = one_sided(r, all_bins[all_bins.ap == a]).assign(ap=a)
        base = fit.iloc[0].baseline
        for num, time in enumerate([r.btjd1, r.btjd2], 1):
            idx = (
                (quality == 0)
                & np.isfinite(f)
                & np.isfinite(sigma)
                & (abs(t - time) <= 15 / 1440)
            )
            frames.append(
                pd.DataFrame(
                    {
                        "ap": a,
                        "endpoint": num,
                        "btjd": t[idx],
                        "flux": f[idx],
                        "error": sigma[idx],
                    }
                )
            )
            fit[f"n{num}"] = int(idx.sum())
            fit[f"near{num}"] = (
                1 - np.median(f[idx]) / base if idx.sum() >= 5 and base > 0 else np.nan
            )
        for visit, row in visits.iterrows():
            dt = (t - row.btjd) * 86400
            good = (quality == 0) & np.isfinite(f) & np.isfinite(sigma)
            mask = good & (abs(dt) <= 900)
            near = np.argmin(np.where(good, abs(dt), np.inf))
            windows.append(
                {
                    "visit": visit,
                    "ap": a,
                    "hmjd": row.hmjd,
                    "btjd": row.btjd,
                    "ztf_loss": 1 - row.flux,
                    "n": int(mask.sum()),
                    "nearest_s": dt[near],
                    "tess_loss": 1 - np.median(f[mask]) / base
                    if mask.sum() >= 5 and base > 0
                    else np.nan,
                }
            )
            samples.append(
                pd.DataFrame(
                    {
                        "visit": visit,
                        "ap": a,
                        "delta_s": dt[mask],
                        "flux": f[mask],
                        "error": sigma[mask],
                    }
                )
            )
        scores.append(fit)
    results = pd.concat(scores, ignore_index=True)
    write(results, "edge")
    write(pd.DataFrame(windows), "visits")
    write(pd.concat(samples, ignore_index=True), "samples")
    print(pd.DataFrame(windows).round(5).to_string(index=False))
    write(pd.concat(frames, ignore_index=True), "endpoints")
    print(results.round(4).to_string(index=False))


if __name__ == "__main__":
    main()
