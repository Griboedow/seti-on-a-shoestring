"""Withhold one night entirely. Predict contrasts and calibrate with independent test nights."""
from pathlib import Path
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent
PROJECT = ROOT.parents[1]
PAIR = ["63976a", "63980a"]
NIGHT = 2457289
BIN = 15/1440
MAG = np.log(10)/2.5


def inputs():
    fit = pd.read_csv(PROJECT / "epoch/fits.csv").query(
        "mode == 'joint' and band == 'rv' and not elliptic").iloc[0]
    clock = (fit.period, fit.epoch)
    optical = pd.read_csv(ROOT / "optical.csv.gz")
    optical["unit"] = np.floor(optical.bjd - .25).astype(int)
    optical["flip"] = np.cos(np.radians(optical.angle)) < 0
    key = ["unit", "tel", "segment", "version", "flip"]
    optical["block"] = optical.groupby(key).ngroup()
    optical["weight"] = np.maximum(.002, optical.err*MAG)**-2
    optical["obs"] = -100*MAG*optical.mag
    tables = {"ME" + str(k): g.sort_values("bjd").reset_index(drop=True)
              for k, g in optical.groupby("tel")}
    ir = pd.read_csv(PROJECT / "floor/target.csv").query("run == 'neo'")
    ir = ir.merge(pd.read_csv(PROJECT / "five/remnant/scales.csv"), on="scan_id",
                  validate="one_to_one").sort_values("mjd").reset_index(drop=True)
    assert len(ir) == 289 and ir.n_all.min() >= 10
    # Recover BJD from the stored barycentric phases and unambiguous UTC cycle.
    turns = np.rint((ir.mjd + 2400000.5-fit.epoch)/fit.period - ir.phase)
    ir["bjd"] = (turns + ir.phase)*fit.period + fit.epoch
    assert (abs(ir.bjd-ir.mjd-2400000.5) < .01).all()
    ir["block"] = ir["unit"] = ir.visit
    ir["obs"] = 100*np.log(ir.y)
    ir["weight"] = ir.w*ir.y**2
    tables["W2"] = ir
    selected = ir.set_index("scan_id").loc[PAIR]
    assert selected.visit.nunique() == 1
    assert np.all(np.floor(selected.bjd-.25) == NIGHT)
    return tables, clock, selected.bjd.values, selected.visit.iloc[0]


def optical_windows(tables, centers):
    """Select one lag-matched pair by timing and configuration alone."""
    series = {k: v for k, v in tables.items() if k != "W2"}
    nights = sorted(set.union(*(set(d.unit) for d in series.values())))
    chosen = {name: {} for name in series}
    for night in nights:
        groups = {name: d[d.unit == night] for name, d in series.items()}
        starts = sorted(set.union(*(set(d.bjd) for d in groups.values())))
        best = (0, 0)
        if night == NIGHT:
            starts = [centers[0]]
        by_tel = [(name, d.bjd.values, d.block.values, d.index.to_numpy())
                  for name, d in groups.items()]
        for t in starts:
            windows, size = {}, 0
            for name, times, block, idx in by_tel:
                a = abs(times - t) <= BIN
                b = abs(times - (t+centers[1]-centers[0])) <= BIN
                if min(a.sum(), b.sum()) < 2 or len(set(block[a | b])) != 1:
                    continue
                windows[name] = idx[a], idx[b]
                size += min(4, a.sum()) + min(4, b.sum())
            score = (len(windows), size)
            if score > best:
                best = score
                selected = windows
        if best[0]:
            for name, window in selected.items():
                chosen[name][night] = [window]
    return chosen


def infrared_windows(d, hold, lag):
    windows = {}
    for unit, g in d.groupby("unit"):
        if unit == hold:
            i, j = [d.index[d.scan_id == scan].item() for scan in PAIR]
            windows[unit] = [(np.array([i]), np.array([j]))]
        else:
            t = g.bjd.values
            a, b = np.where(abs(t[None, :] - t[:, None] - lag) <= BIN)
            if len(a):
                windows[unit] = [(g.index.to_numpy()[[i]], g.index.to_numpy()[[j]])
                                 for i, j in zip(a, b)]
    return windows


def features(d, clock, model):
    period, epoch = clock
    phase = (d.bjd.values - epoch)/period * (2*np.pi)
    x = np.stack([np.cos(phase), np.sin(phase), np.cos(2*phase), np.sin(2*phase)], axis=1)
    if model in ["conditions", "joint"]:
        z = d[["airmass", "common", "fwhm", "zero"]].to_numpy()
        x = z if model == "conditions" else np.column_stack((x, z))
    return x


def center(x, w, group):
    # Each block is confined to one training unit. No test-night offsets are fitted.
    sums = np.bincount(group, weights=w)
    sums[sums == 0] = 1
    return np.column_stack([v - (np.bincount(group, weights=w*v)/sums)[group] for v in x.T])


def forecast(d, clock, model, excluded, counts=None):
    """Return only the modeled terms, without fitting any held-out intercept."""
    w, y = d.weight.values, d.obs.to_numpy()
    if model == "field":
        y = y - 100*np.log(d["all"].values)
    X = features(d, clock, model)
    train = ~np.isin(d.unit.values, excluded)
    cols = np.column_stack((X[train], y[train]))
    group = d.block.values[train]
    residual = center(cols, w[train], group)
    wt = w[train] if counts is None else w[train]*counts[train]
    data = residual * np.sqrt(wt[:, None])
    coef, _, rank, _ = np.linalg.lstsq(data[:, :-1], data[:, -1], rcond=None)
    assert rank == X.shape[1]
    return y, X @ coef


def contrast(y, a, b):
    return float(np.median(y[b]) - np.median(y[a]))


def calibration(tables, clock, windows, hold):
    output = []
    for name, d in tables.items():
        models = ["orbit", "field"] if name == "W2" else ["orbit", "conditions", "joint"]
        for unit, cases in windows[name].items():
            for model in models:
                y, pred = forecast(d, clock, model, [unit, hold[name]])
                for a, b in cases:
                    obs = contrast(y, a, b)
                    expected = contrast(pred, a, b)
                    output.append(dict(series=name, unit=unit, selected=unit == hold[name], model=model,
                        first=d.bjd.iloc[a[0]], second=d.bjd.iloc[b[0]], n1=len(a), n2=len(b),
                        observed=obs, predicted=expected, residual=obs-expected,
                        rows1=" ".join(map(str, a)), rows2=" ".join(map(str, b))))
    return pd.DataFrame(output)


def main():
    tables, clock, centers, visit = inputs()
    windows = optical_windows(tables, centers)
    windows["W2"] = infrared_windows(tables["W2"], visit, centers[1]-centers[0])
    hold = {"ME2": NIGHT, "ME6": NIGHT, "W2": visit}
    results = calibration(tables, clock, windows, hold)
    print("Selected, log percentage points")
    print(results[results.selected].to_string(index=False))
    print(results[~results.selected].groupby(["model","series"]).unit.agg(["nunique","size"]))
    results.to_csv(ROOT / "forecasts.csv", index=False, float_format="%.10f")


if __name__ == "__main__":
    main()
