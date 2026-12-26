"""Independent score checks without block design matrices or lens Newton steps."""

from pathlib import Path

import numpy as np
import pandas as pd
from scipy.constants import c
from scipy.optimize import brentq

from model import LENGTH, WAVE, K, inject

HERE = Path(__file__).resolve().parent


def ranked(x):
    v = pd.Series(x).rank().to_numpy() - (len(x) + 1) / 2
    return v / max(np.linalg.norm(v), 1)


def halfcheck(g, rng):
    selected = []
    for i in range(1, len(g) - 1):
        gaps = np.diff(g[["0_mjd", "1_mjd"]].iloc[i - 1 : i + 2], axis=0)
        if gaps.min() >= 5 and gaps.max() <= 90:
            selected.append(i)
    selected = selected[: len(selected) // 4 * 4]
    if len(selected) < 16:
        return None
    dms = []
    fluxes = []
    for prefix in ("0_", "1_"):
        t = g[prefix + "mjd"].to_numpy()
        d = g[prefix + "dm"].to_numpy()
        slopes = np.diff(d) / np.diff(t)
        curv = 2 * np.diff(slopes) / (t[2:] - t[:-2])
        dms.append(ranked(curv[np.array(selected) - 1]))
        time = t[selected]
        angle = 2 * np.pi * time / 365.25
        design = np.column_stack(
            [np.ones_like(time), time - time.mean(), np.sin(angle), np.cos(angle)]
        )
        l = np.log(g[prefix + "flux"].to_numpy()[selected]) + 1.6 * np.log(
            g[prefix + "reference"].to_numpy()[selected]
        )
        residual = l - design @ np.linalg.lstsq(design, l, rcond=None)[0]
        fluxes.append(ranked(residual))
    nb = len(selected) // 4
    perms = rng.permuted(np.tile(np.arange(nb), (8191, 1)), axis=1)
    shuffle = (4 * perms[..., None] + np.arange(4)).reshape(8191, len(selected))
    rows = np.vstack([np.arange(len(selected)), shuffle])
    scores = np.stack([-fluxes[1 - j][rows] @ dms[j] for j in (0, 1)])
    return len(selected), dms[0] @ dms[1], scores


def image(y, beta):
    return brentq(lambda x: x + beta * np.sin(x) - y, y - 1, y + 1, xtol=1.0e-14)


def raycheck(g, r, i):
    # Reconstruct the first phase and four measured visits with root-finding.
    beta0 = 0.1
    low = float(r.pair[1:])
    obs = {
        k[2:]: np.vstack((g[k], g["1_" + k[2:]]))
        for k in g.columns
        if k.startswith("0_")
    }
    obs["nominal"] = low
    start = np.random.default_rng([58342, i, 2]).uniform(0, 2 * np.pi)
    _, _, dm, logflux = next(inject(obs, i))
    for j in (0, 1):
        for k in (0, -1):
            t = obs["mjd"][j, k]
            ratio = obs["ratio"][j, k]
            bw = obs["bw"][j, k]
            high = bw / (1 - 1 / ratio)
            nu = np.linspace(high - bw, high, 16)
            y = (2 * np.pi * (t - 50000) / 240 + start) % (2 * np.pi)
            x = []
            gain = []
            for freq in nu:
                beta = beta0 * (low / freq) ** 2
                x.append(image(y, beta))
                delta = 1.0e-5
                gain.append(
                    (image(y + delta, beta) - image(y - delta, beta)) / (2 * delta)
                )
            measured = np.exp(logflux[0, j, k]) / obs["flux"][j, k]
            np.testing.assert_allclose(measured, np.mean(gain), atol=1.0e-8)
            delay = (np.asarray(x) - y) ** 2 / (
                2 * c * LENGTH * WAVE**2
            ) + r.amplitude * np.cos(x) * K / nu**2
            slope = np.polyfit(K / nu**2, delay, 1)[0]
            np.testing.assert_allclose(
                slope, dm[0, j, k] - obs["dm"][j, k], atol=1.0e-10
            )


def run():
    data = pd.read_csv(HERE / "visits.csv.gz")
    results = pd.read_csv(HERE / "results.csv")
    i = 0
    count = 0
    for (name, pair), g in data.groupby(["star", "pair"]):
        rng = np.random.default_rng([58342, i, 0])
        split = len(g) // 2
        a = halfcheck(g.iloc[:split], rng)
        b = halfcheck(g.iloc[split:], rng)
        if a is None or b is None:
            continue
        obs = results.iloc[i]
        assert name == obs.star and pair == obs.pair
        assert (a[0], b[0]) == (obs.trips1, obs.trips2)
        count += a[0] + b[0]
        np.testing.assert_allclose([a[1], b[1]], [obs.dm1, obs.dm2], atol=1.0e-9)
        np.testing.assert_allclose(
            [*a[2][:, 0], *b[2][:, 0]],
            [obs.low_to_high1, obs.high_to_low1, obs.low_to_high2, obs.high_to_low2],
            atol=1.0e-9,
        )
        for sign, effect, p in [
            (1, obs.statistic, obs.p),
            (-1, obs.focus, obs.focus_p),
        ]:
            stat = (sign * (a[2] + b[2]) / 2).min(axis=0)
            tail = np.mean(stat >= stat[0] - 1.0e-12)
            np.testing.assert_allclose([stat[0], tail], [effect, p], atol=1.0e-9)
        raycheck(g, obs, i)
        i += 1
    assert len(results) == i == 42 and results["pass"].sum() == 0
    r = pd.read_csv(HERE / "recovery.csv")
    assert list(r.groupby(["gamma", "quarter"])["pass"].sum()) == [
        0,
        28,
        59,
        127,
        0,
        157,
    ]
    print(
        "Verified",
        count,
        "triples and all",
        i,
        "paired rank tests. Ray gains and DM shifts agreed.",
    )


if __name__ == "__main__":
    run()
