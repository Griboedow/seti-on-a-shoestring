"""Cross-receiver lens predictions with chronological replication and block controls."""

from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import rankdata

from model import NNULL, NPHASE, amplitude, inject, nulls, random, scale

HERE = Path(__file__).resolve().parent
N_SHUFFLE = 8191


def halves(t, size=4):
    result = []
    for part in (np.arange(t.shape[1] // 2), np.arange(t.shape[1] // 2, t.shape[1])):
        gaps = np.diff(t[:, part])
        ok = ((gaps >= 5) & (gaps <= 90)).all(axis=0)
        idx = part[1:-1][ok[1:] & ok[:-1]]
        result.append(idx[: len(idx) // size * size])
    return result


def observations():
    df = pd.read_csv(HERE / "visits.csv.gz")
    for (star, pair), g in df.groupby(["star", "pair"], sort=True):
        obs = {
            k[2:]: np.vstack((g[k], g["1_" + k[2:]]))
            for k in g.columns
            if k.startswith("0_")
        }
        if min(map(len, halves(obs["mjd"]))) < 16:
            continue
        obs.update(star=star, pair=pair, nominal=float(pair[1:]))
        yield obs


def curvature(t, idx):
    # Operator for a nonuniform second derivative, t in days.
    a = t[:, idx] - t[:, idx - 1]
    b = t[:, idx + 1] - t[:, idx]
    m = np.zeros((2, len(idx), t.shape[1]))
    rows = np.arange(len(idx))
    m[:, rows, idx - 1] = 2 / (a * (a + b))
    m[:, rows, idx] = -2 / (a * b)
    m[:, rows, idx + 1] = 2 / (b * (a + b))
    return m


def detrend(t):
    centered = (t - t.mean(axis=1, keepdims=True)) / 365.25
    design = np.stack(
        [
            np.ones_like(t),
            centered,
            np.cos(2 * np.pi * centered),
            np.sin(2 * np.pi * centered),
        ],
        axis=-1,
    )
    return np.eye(t.shape[1]) - design @ np.linalg.pinv(design)


def unitrank(data):
    q = rankdata(data, axis=-1) - (data.shape[-1] + 1) / 2
    length = np.linalg.norm(q, axis=-1, keepdims=True)
    return q / np.where(length > 0, length, 1)


def pairings(m, size, rng):
    # Each row has ones only where two blocks meet under a common permutation.
    blocks = m // size
    order = rng.permuted(
        np.broadcast_to(np.arange(blocks), (N_SHUFFLE, blocks)), axis=1
    )
    return (np.arange(blocks) == order[..., None]).reshape(N_SHUFFLE, -1).astype(float)


def summarize(name, d):
    print(name, len(d), d["pass"].sum(), "passes, lowest p", d["p"].min(), flush=True)


class Check:
    def __init__(self, obs, index, block=4, shuffles=True):
        self.obs = obs
        self.block = block
        self.idx = halves(obs["mjd"], block)
        self.m = [curvature(obs["mjd"], j) for j in self.idx]
        self.trend = [detrend(obs["mjd"][:, j]) for j in self.idx]
        if shuffles:
            rng = random(index, int(block == 8))
            self.perm = np.hstack([pairings(len(idx), block, rng) for idx in self.idx])
        self.adjust = 1.6 * np.log(
            obs["reference"] / np.median(obs["reference"], axis=1, keepdims=True)
        )

    def measures(self):
        o = self.obs
        full = np.concatenate(self.m, axis=1)
        factor = scale(o["nominal"])
        prediction = (full @ o["dm"][..., None])[..., 0] * factor
        error = np.linalg.norm(full * o["sigma"][:, None, :], axis=-1) * factor
        properties = {
            "pairs": len(o["mjd"][0]),
            "trips1": len(self.idx[0]),
            "trips2": len(self.idx[1]),
            "max_gap_d": np.abs(np.diff(o["mjd"], axis=0)).max(),
            "amplitude": amplitude(o["nominal"]),
        }
        for band, tag in enumerate(["low", "high"]):
            properties["median_abs_" + tag] = np.median(abs(prediction[band]))
            properties["median_noise_" + tag] = np.median(error[band])
        return properties

    def matrices(self, dm, logflux, adjust=True):
        """Return half-sample correlations and all cross-block dot products."""
        x = np.asarray(dm).reshape(-1, *self.obs["dm"].shape)
        y = np.asarray(logflux).reshape(-1, *self.obs["flux"].shape)
        if adjust:
            y = y + self.adjust
        concur = []
        observed = []
        products = []
        for j, m, trend in zip(self.idx, self.m, self.trend, strict=True):
            a = unitrank(np.einsum("bij,sbj->sbi", m, x))
            b = unitrank(np.einsum("bij,sbj->sbi", trend, y[..., j]))
            concur.append((a[:, 0] * a[:, 1]).sum(axis=-1))
            # Column 0 predicts upper receiver flux from the lower receiver DM.
            b = b[:, ::-1]
            observed.append(-(a * b).sum(axis=-1))
            blocks = (2, -1, self.block)
            aa = a.reshape(len(a), *blocks)
            bb = b.reshape(len(b), *blocks)
            dot = aa @ bb.swapaxes(-1, -2)
            products.append(-0.5 * dot.reshape(len(dot), 2, -1))
        rho = np.stack(observed, axis=-1)
        agree = np.stack(concur, axis=-1)
        return (
            rho,
            np.broadcast_to(agree, (len(rho), 2)),
            np.concatenate(products, axis=2),
        )

    def evaluate(self, dm, logflux, threshold, adjust=True):
        rho, agree, dot = self.matrices(dm, logflux, adjust)
        mean = rho.mean(axis=-1)
        inverse = mean.min(axis=1)
        forward = -mean.max(axis=1)
        p = np.zeros(len(rho))
        q = np.zeros(len(rho))
        for first in range(0, len(rho), 64):
            s = slice(first, first + 64)
            z = (dot[s].reshape(-1, dot.shape[-1]) @ self.perm.T).reshape(
                -1, 2, N_SHUFFLE
            )
            p[s] = ((z.min(axis=1) >= inverse[s, None] - 1e-12).sum(axis=1) + 1) / (
                N_SHUFFLE + 1
            )
            q[s] = ((-z.max(axis=1) >= forward[s, None] - 1e-12).sum(axis=1) + 1) / (
                N_SHUFFLE + 1
            )
        good = (agree.min(axis=-1) > 0) & (agree.mean(axis=-1) >= 0.2)
        return pd.DataFrame(
            {
                "dm1": agree[:, 0],
                "dm2": agree[:, 1],
                "low_to_high1": rho[:, 0, 0],
                "low_to_high2": rho[:, 0, 1],
                "high_to_low1": rho[:, 1, 0],
                "high_to_low2": rho[:, 1, 1],
                "statistic": inverse,
                "p": p,
                "pass": good
                & (rho.min(axis=(1, 2)) > 0)
                & (inverse >= 0.25)
                & (p <= threshold),
                "focus": forward,
                "focus_p": q,
                "focus_pass": good
                & (rho.max(axis=(1, 2)) < 0)
                & (forward >= 0.25)
                & (q <= threshold),
            }
        )


def run():
    survey = list(observations())
    threshold = 0.05 / len(survey)
    print("Eligible", len(survey), "threshold", threshold, flush=True)
    results, controls, recovery, calibration = [], [], [], []
    null_totals = {k: np.zeros((2, NNULL), int) for k in (3, 4)}
    for index, obs in enumerate(survey):
        key = {"star": obs["star"], "pair": obs["pair"]}
        check = Check(obs, index)
        d = obs["dm"]
        f = np.log(obs["flux"])
        row = check.evaluate(d, f, threshold).iloc[0].to_dict()
        results.append({**key, **check.measures(), **row})
        for case, test, adjust in [
            ("raw", check, False),
            ("eight", Check(obs, index, 8), True),
        ]:
            control = test.evaluate(d, f, threshold, adjust).iloc[0].to_dict()
            controls.append({**key, "case": case, **control})
        for gamma, angle, dm_new, flux_new in inject(obs, index):
            r = check.evaluate(dm_new, flux_new, threshold)
            assert len(r) == NPHASE
            recovery.append(
                {
                    **key,
                    "gamma": gamma,
                    "quarter": int(angle > 0),
                    "trials": NPHASE,
                    "pass": r["pass"].sum(),
                    "focus_pass": r["focus_pass"].sum(),
                    "median_stat": r.statistic.median(),
                    "median_p": r.p.median(),
                }
            )
        for k in (3, 4):
            fake = nulls(obs, index, k)
            r = check.evaluate(fake, f, threshold)
            assert len(r) == NNULL
            null_totals[k][0] += r["pass"].to_numpy()
            null_totals[k][1] += r["focus_pass"].to_numpy()
            calibration.append(
                {
                    **key,
                    "scale_d": 90 if k == 3 else 360,
                    "trials": NNULL,
                    "pass": r["pass"].sum(),
                    "focus_pass": r["focus_pass"].sum(),
                    "p_under_005": (r.p <= 0.05).sum(),
                    "p_under_corrected": (r.p <= threshold).sum(),
                    "median_p": r.p.median(),
                }
            )
        print(index, key, flush=True)
    for k, total in null_totals.items():
        calibration.append(
            {
                "star": "any",
                "pair": "all",
                "scale_d": 90 if k == 3 else 360,
                "trials": NNULL,
                "pass": np.count_nonzero(total[0]),
                "focus_pass": np.count_nonzero(total[1]),
            }
        )
    for name, data in [
        ("results", results),
        ("controls", controls),
        ("recovery", recovery),
        ("calibration", calibration),
    ]:
        table = pd.DataFrame(data)
        table.to_csv(HERE / (name + ".csv"), index=False, float_format="%.10g")
        if name in ("results", "controls"):
            summarize(name, table)


if __name__ == "__main__":
    run()
