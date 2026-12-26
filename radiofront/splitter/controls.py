"""Use independent ASKAP cross-hands and inspect baselines at the frozen delay."""

import json
import sys
import warnings

import numpy as np
import pandas as pd

from inputs import HERE, load, local_median, profile, source
from search import basis, controls, filter_rows, residual, ripple, templates

sys.path.insert(0, str(HERE.parent / "poles"))
from reduce import literals

TAU = 44.225


def askap_reduce(sb, epoch):
    metadata = json.loads((HERE.parent / "poles" / "inputs.json").read_text())

    def file(name):
        return source(14043008, name, metadata[name])

    toas = file("J1839_ToA.tim").read_text().splitlines()
    time = 86400 * float(next(row.split()[2] for row in toas if epoch in row))
    _, fr, ts, _, _, ds = literals(file(f"SB{sb}_J1839-07_askap.pkl"))
    f = np.frombuffer(fr, "<f8") / 1e6
    dt = np.frombuffer(ts, "<f8") - time
    visibility = np.frombuffer(ds, "<c8").reshape(len(dt), len(f), 4)
    valid = np.isfinite(visibility).all(axis=2) & (visibility != 0).all(axis=2)
    intensity = (visibility[:, :, 0].real + visibility[:, :, 3].real) / 2
    circular = (visibility[:, :, 1].imag - visibility[:, :, 2].imag) / 2
    y = np.where(
        valid[..., None], np.stack((intensity, circular), axis=-1), np.nan
    ).astype(float)
    outside = (abs(dt) >= 300) & (abs(dt) <= 900)
    off = y[outside]
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        sigma = 1.4826 * np.nanmedian(abs(off - np.nanmedian(off, axis=0)), axis=0)
        use = (sigma > 0).all(axis=1) & (valid[outside].sum(axis=0) >= 60)
        intervals = []
        for offset in (-500, 0, 500):
            k = np.sort(np.argsort(abs(dt - offset))[:12])
            assert np.max(abs(dt[k] - offset)) <= 66
            use &= valid[k].sum(axis=0) >= 10
            intervals.append(np.nanmean(y[k], axis=0))
            if offset == 0:
                use &= (valid[k[:6]].sum(axis=0) >= 5) & (valid[k[6:]].sum(axis=0) >= 5)
                halves = np.nanmean(y[k, :, 1].reshape(2, 6, len(f)), axis=1)
    left, on, right = intervals
    index = np.flatnonzero(use)
    smooth = local_median(index, sigma[index], 20)
    keep = ((sigma[index] >= smooth / 3) & (sigma[index] <= 3 * smooth)).all(axis=1)
    index = index[keep]
    assert len(index) >= 128
    baseline = (left + right) / 2
    excess = (on - baseline)[index]
    blank = right[:, 1] - left[:, 1]
    first, last = halves - baseline[:, 1]
    return {
        "index": index,
        "freq": f[index],
        "i": excess[:, 0],
        "v": excess[:, 1],
        "width": np.ones(len(index)),
        "first": first[index],
        "last": last[index],
        "blank": blank[index],
        "sigma_i": sigma[index, 0],
        "sigma_v": sigma[index, 1],
        "env": np.maximum(0, local_median(index, excess[:, 0], 10)),
    }


def amplitude(d, y):
    b = basis(d, "v")
    t = filter_rows(ripple(d, TAU), b)[0]
    r = filter_rows(np.atleast_2d(y), b)[0]
    return (t @ r) / (t @ t)


def askap_score(d, seed, added):
    b = basis(d, "v")
    t = templates(d, TAU, b)
    extra = ripple(d, TAU)[0] * added
    y = d["v"] + extra
    score = t[0] @ residual(y, b)[0]
    c = controls(d, t, b, np.array([TAU]), extra)
    measured = t[0] * residual(d["v"], b)[0]
    vals = np.bincount(d["index"] // 16, weights=measured, minlength=18)
    rng = np.random.default_rng(seed)
    flips = 2 * rng.integers(2, size=(4095, 18)) - 1
    null = flips @ vals
    p = (1 + np.count_nonzero(abs(null) >= abs(score))) / 4096
    passed = (
        p <= 0.025
        and np.sign(score) * c["first"][0] > 0
        and np.sign(score) * c["last"][0] > 0
        and abs(score) > max(abs(c["blank"][0]), abs(c["I"][0]))
    )
    return {
        "added": added,
        "channels": len(y),
        "amplitude": amplitude(d, y),
        "score": score,
        "p": p,
        **{name: value[0] for name, value in c.items()},
        "passed": passed,
    }


def askap():
    rows = []
    for i, (tag, sb, key) in enumerate(
        [("feb", 58753, "epoch4"), ("mar", 60091, "epoch7")]
    ):
        d = askap_reduce(sb, key)
        np.savez_compressed(HERE / (tag + ".npz"), **d)
        for added in [0, -0.0443]:
            rows.append({"epoch": tag, **askap_score(d, 8830 + i, added)})
    table = pd.DataFrame(rows)
    table.to_csv(HERE / "ASKAP.csv", index=False, float_format="%.9g")
    print(table.to_string(index=False))


def meerkat():
    rows = []
    for band in ["UHF", "S", "overlap"]:
        d = load("S" if band == "S" else "UHF")
        if band == "overlap":
            d = {
                key: value[(d["freq"] >= 799.990741) & (d["freq"] <= 1086.990741)]
                for key, value in d.items()
            }
        b = basis(d, "v")
        t = templates(d, TAU, b)
        contributions = t[0] * residual(d["v"], b)[0]
        rows.append(
            {
                "band": band,
                "n": len(contributions),
                "amplitude": amplitude(d, d["v"]),
                "score": contributions.sum(),
                "max_channel": np.max(abs(contributions)),
                "effective_channels": 1 / (t[0] ** 4).sum(),
            }
        )
    result = pd.DataFrame(rows)
    print(result)
    result.to_csv(HERE / "amplitudes.csv", index=False, float_format="%.9g")
    d = load("UHF")
    b = basis(d, "v")
    t = templates(d, TAU, b)[0]
    _, _, _, raw = profile("UHF")
    raw = raw[d["index"]].reshape(len(t), 16, 32, 2).mean(axis=2)
    data = []
    for i, (intensity, circular) in enumerate(raw.transpose(1, 2, 0)):
        data.append(
            [
                i * 32,
                np.median(intensity / d["sigma_i"]),
                amplitude(d, circular),
                t @ residual(circular, b)[0],
            ]
        )
    base = pd.DataFrame(data, columns=["start", "median_i", "amplitude", "score"])
    base.to_csv(HERE / "baseline.csv", index=False, float_format="%.9g")
    print(base)


if __name__ == "__main__":
    askap()
    meerkat()
