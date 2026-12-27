"""Measure the run covering the Gaia bin and bracket it with return measurements."""

from hashlib import sha256
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent
OLD = ROOT.parents[1] / "isolated" / "baseline"
BANDS = ["simple", "fitted"]


def cases():
    file = OLD / "comparison.csv"
    assert (
        sha256(file.read_bytes()).hexdigest()
        == "8f0cc5bf6c1fe70f28058c4535c6d951c28d1a6b6d1370c3f435832137d33f63"
    )
    d = pd.read_csv(file)
    for sid in d.loc[d.long, "source_id"]:
        yield sid, 0, 0
    controls = pd.read_csv(OLD / "equal.csv")
    for row in controls[controls["shift"] != 0].itertuples():
        for width in (0, 6, 48, 60):
            yield row.source_id, row.shift, width


def returns(mask, side):
    k = mask.index[mask & (mask.index * side > 0)].to_numpy() * side
    # Use the outer edge, one hour beyond the farther of two adjacent centers.
    pairs = set(k).intersection(set(k + 2))
    return min(pairs) + 1 if pairs else np.nan


def measure(d, shift, width, mode):
    if mode == "segment":
        ids = d.hours.diff().gt(12).cumsum()
        d = d[ids == ids.loc[(d.hours - 24 * shift).abs().idxmin()]]
    basic = {
        "source_id": d.source_id.iloc[0],
        "sector": d.sector.iloc[0],
        "mode": mode,
        "shift": shift,
        "injected_hours": width,
    }
    good = d[d.fitted.notna()]
    t = good.hours.to_numpy() - 24 * shift
    assert min(abs(t)) < 0.25
    scale = good.expected.iloc[0]
    values = good[BANDS].to_numpy() / scale
    if width:
        overlap = np.clip(
            np.minimum(t + 0.25, width / 2) - np.maximum(t - 0.25, -width / 2), 0, 0.5
        )
        values -= 2 * overlap[:, None]
    outside = abs(t) > 72
    if outside.sum() < 200:
        return dict(**basic, state="unavailable"), pd.DataFrame()
    normal = np.median(values[outside], axis=0)
    key = 2 * np.floor((t + 1) / 2).astype(int)
    index = pd.Index(np.arange(min(-72, key.min()), max(72, key.max()) + 1, 2), name="hours")
    f = pd.DataFrame(normal - values, columns=BANDS)
    bins = f.groupby(key).median().reindex(index)
    bins["n"] = f.groupby(key).size().reindex(index, fill_value=0)
    bins.loc[bins.n < 3, BANDS] = np.nan
    ref = bins.loc[abs(index) > 72, BANDS].dropna()
    if len(ref) < 30:
        return dict(**basic, state="unavailable"), pd.DataFrame()
    scatter = 1.4826 * (ref - ref.median()).abs().median()
    bins["low"] = (bins[BANDS] >= 0.5).all(axis=1)
    bins["clear"] = (bins[BANDS] + 2 * scatter < 0.5).all(axis=1)
    start = end = 0
    low = set(index[bins.low])
    if 0 in low:
        while start - 2 in low:
            start -= 2
        while end + 2 in low:
            end += 2
        length = 1 + (end - start) // 2
    else:
        length = 0
    before = returns(bins.clear, -1)
    after = returns(bins.clear, 1)
    high = before + after
    inner = max(0, 2 * length - 4)
    state = "sustained" if inner >= 48 else ("bracketed" if high < 48 else "unresolved")
    assert not (inner >= 48 and high < 48)
    return {
        **basic,
        "expected": scale,
        "baseline_n": outside.sum(),
        "reference_bins": len(ref),
        "simple_mad": scatter.simple,
        "fitted_mad": scatter.fitted,
        "simple_center": bins.loc[0, "simple"],
        "fitted_center": bins.loc[0, "fitted"],
        "center_n": bins.loc[0, "n"],
        "missing_24": int((bins.loc[-24:24, "n"] < 3).sum()),
        "low_bins": length,
        "first": start if length else np.nan,
        "last": end if length else np.nan,
        "inner_hours": inner,
        "before": before,
        "after": after,
        "outer_hours": high,
        "state": state,
    }, bins.loc[-72:72].reset_index()


def run():
    curves = pd.read_csv(ROOT / "curves.csv.gz")
    groups = {sid: g for sid, g in curves.groupby("source_id")}
    summary = []
    traces = []
    for mode in ("sector", "segment"):
        for sid, shift, width in cases():
            record, bins = measure(groups[sid], shift, width, mode)
            summary.append(record)
            if shift == 0:
                traces.append(bins.assign(source_id=sid, mode=mode))
    d = pd.DataFrame(summary)
    for name, q in [
        ("events", d[d["shift"] == 0]),
        ("controls", d[d["shift"] != 0]),
        ("profiles", pd.concat(traces)),
    ]:
        q.to_csv(ROOT / (name + ".csv"), index=False, float_format="%.14g")
    print(d[d["shift"] == 0].round(3).to_string(index=False))
    off = d[d["shift"] != 0]
    print(pd.crosstab([off["mode"], off.injected_hours], off.state))


if __name__ == "__main__":
    run()
