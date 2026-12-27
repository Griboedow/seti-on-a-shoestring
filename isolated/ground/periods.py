"""Blind g+r box search. This step never reads space photometry or its times."""

import sys
import time

import numpy as np
import pandas as pd
from acquire import ROOT, STARS
from astropy.timeseries import BoxLeastSquares

SEGMENTS = [
    (0.25, 0.4, 0.04),
    (0.4, 0.6, 0.04),
    (0.6, 0.8, 0.04),
    (0.8, 8, 0.04),
    (8, 40, 0.08),
    (40, 200, 0.12),
    (200, 500, 0.20),
]
SEEDS = [2.71828, 11.37]
ZERO = 2459000


def phase(t, p, epoch):
    return ((t - epoch + 0.5 * p) % p) - 0.5 * p


def lightcurve(tic):
    return pd.read_csv(ROOT / f"ztf_{tic}.csv.gz").query('state=="used"').sort_values("bjd")


class Trial:
    def __init__(self, tic, inject=None, band=None):
        d = lightcurve(tic)
        if band is not None:
            d = d[d.band == band]
        self.tic = tic
        self.t = d.bjd.to_numpy() - ZERO
        self.span = np.ptp(self.t)
        self.night = d.night.to_numpy()
        self.color = d.band.to_numpy()
        self.noise = d.noise.to_numpy()
        self.loss = d.loss.to_numpy()
        if inject:
            center = self.t[0] + 0.31 * inject
            hit = abs(phase(self.t, inject, center)) <= 0.06
            self.loss = np.where(hit, self.loss + 0.15 * (1 - self.loss), self.loss)
            self.seed = {
                "input_period": inject,
                "input_epoch": center + ZERO,
                "n_injected": int(hit.sum()),
                "nights_injected": len(np.unique(self.night[hit])),
            }
        self.limited = np.clip(self.loss, -12 * self.noise, 12 * self.noise)
        self.weights = 1 / self.noise**2
        self.model = BoxLeastSquares(self.t, -self.limited, dy=self.noise)

    def highest(self, periods, durations, over, n):
        z = self.model.power(periods, durations, method="fast", oversample=over, objective="snr")
        score = np.asarray(z.power)
        good = (
            np.isfinite(score)
            & (score >= np.r_[-np.inf, score[:-1]])
            & (score >= np.r_[score[1:], -np.inf])
        )
        peak = np.flatnonzero(good)
        if not len(peak):
            return []
        choice = peak[np.argsort(score[peak])[::-1][:n]]
        return [
            (float(score[i]), float(z.period[i]), float(z.transit_time[i]), float(z.duration[i]))
            for i in choice
        ]

    def grid(self):
        points, count = [], 0
        for a, b, width in SEGMENTS:
            n = int(np.ceil(np.log(b / a) * 3 * self.span / width))
            trial = np.geomspace(a, b, n, endpoint=False)
            choices = np.arange(1, 5) * width
            choices = choices[choices <= 0.2 * a + 1e-8]
            for chunk in np.array_split(trial, int(np.ceil(n / 50000))):
                points.extend(self.highest(chunk, choices, 4, 150))
            count += n
        self.trials = count
        return sorted(points, reverse=True)

    def levels(self, inside, mask):
        yes, no = inside & mask, ~inside & mask
        if not yes.any() or not no.any():
            return 0.0, 0.0, 0
        w = self.weights
        out = np.average(self.limited[no], weights=w[no])
        depth = np.average(self.limited[yes], weights=w[yes]) - out
        err = np.sqrt(1.0 / w[yes].sum() + 1.0 / w[no].sum())
        return depth, depth / err, int(yes.sum())

    def stats(self, result):
        coarse, p, e, d = result
        t = self.t
        center = e + p * np.rint((np.median(t) - e) / p)
        hit = abs(phase(t, p, center)) <= d / 2
        deep = hit & (self.loss >= np.maximum(0.03, 3 * self.noise))
        cycles = np.rint((t - center) / p).astype(int)
        score_depth, score, n = self.levels(hit, np.ones(len(t), bool))
        nights = len(np.unique(self.night[deep]))
        repeats = len(np.unique(cycles[deep]))
        a = {
            "tic": self.tic,
            "period": p,
            "epoch": center + ZERO,
            "duration": d,
            "score": score,
            "clipped_depth": score_depth,
            "points": n,
            "cycles": len(np.unique(cycles[hit])),
            "deep": int(deep.sum()),
            "deep_nights": nights,
            "deep_cycles": repeats,
            "search_score": coarse,
        }
        for band in ["g", "r"]:
            color = self.color == band
            _depth, snr, num = self.levels(hit, color)
            a[band + "_n"] = num
            a[band + "_score"] = snr
            a[band + "_median"] = np.median(self.loss[hit & color]) if num else np.nan
        a["secondary_score"] = self.levels(
            abs(phase(t, p, center + p / 2)) <= d / 2, np.ones(len(t), bool)
        )[1]
        a["eligible"] = bool(n >= 5 and nights >= 3 and repeats >= 3)
        a["strong"] = bool(a["eligible"] and score >= 10 and min(a["g_score"], a["r_score"]) >= 3)
        return a

    def refine(self, point):
        _, p, _epoch, width = point
        trials = p * (1 + np.linspace(-1.0, 1.0, 45) * width / self.span)
        trials = trials[(trials >= 0.25) & (trials <= 500)]
        widths = np.array([0.50, 0.625, 0.75, 0.875, 1, 1.125, 1.25, 1.5]) * width
        widths = widths[(widths >= 0.0199) & (widths <= 0.20 * min(trials) + 1e-10)]
        if len(widths):
            return [self.stats(v) for v in self.highest(trials, widths, 10, 3)]
        return []

    def aliases(self, best):
        p, d = best["period"], best["duration"]
        values = {"half": p / 2, "double": 2 * p, "day_plus": 1 / (1 + 1 / p)}
        if not np.isclose(p, 1):
            values["day_minus"] = 1 / abs(1 - 1 / p)
        rows = []
        for name, per in values.items():
            if not 0.25 <= per <= 500:
                continue
            candidates = self.refine((0, per, 0, min(d, 0.15 * per)))
            if candidates:
                a = max(candidates, key=lambda x: x["score"])
                rows.append(dict(alias=name, **a))
        return rows

    def run(self):
        peaks = self.grid()
        # Keep distinct local maxima, with a separation of at least two
        # minimum fitted durations of accumulated drift across the data.
        pool, starts = [], []
        for peak in peaks:
            _score, p, _e, d = peak
            if any(abs(q / p - 1) < 2 * min(w, d) / self.span for q, w in starts):
                continue
            a = self.stats(peak)
            if len(starts) < 12 or a["eligible"]:
                starts.append((p, d))
                pool.append(a)
                pool.extend(self.refine(peak))
            if len(starts) >= 75:
                break
        pool.sort(key=lambda u: (u["strong"], u["eligible"], u["score"]), reverse=True)
        unique = []
        for a in pool:
            if a["duration"] > 0.20001 * a["period"]:
                continue
            if any(
                abs(b["period"] / a["period"] - 1)
                < 2 * min(a["duration"], b["duration"]) / self.span
                for b in unique
            ):
                continue
            unique.append(dict(rank=len(unique) + 1, grid_points=self.trials, **a))
            if len(unique) == 3:
                break
        assert unique
        return unique


def scan(inject=False):
    for tic in STARS:
        initial = time.monotonic()
        if not inject:
            b = Trial(tic)
            top = b.run()
            aliases = b.aliases(top[0])
            pd.DataFrame(top).to_csv(ROOT / f"forecast_{tic}.csv", index=False)
            pd.DataFrame(aliases).to_csv(ROOT / f"aliases_{tic}.csv", index=False)
            print(
                tic,
                "ground predictions stored",
                b.trials,
                "trials",
                round(time.monotonic() - initial, 1),
                "s",
                flush=True,
            )
        else:
            rows = []
            for p in SEEDS:
                b = Trial(tic, p)
                forecasts = b.run()
                for a in forecasts:
                    ratio = a["period"] / p
                    aligned = (
                        abs(phase(np.array([b.seed["input_epoch"]]), a["period"], a["epoch"])[0])
                        <= 0.06
                    )
                    direct = abs(ratio - 1) * b.span < 0.12 and aligned
                    harmonic = (
                        min(abs(2 * ratio - 1), abs(0.5 * ratio - 1)) * b.span < 0.12 and aligned
                    )
                    rows.append(dict(**b.seed, **a, direct=direct, harmonic=harmonic))
                print(
                    tic,
                    "injection",
                    len(rows) // 3,
                    "stored",
                    round(time.monotonic() - initial, 1),
                    "s",
                    flush=True,
                )
            pd.DataFrame(rows).to_csv(ROOT / f"injections_{tic}.csv", index=False)


if __name__ == "__main__":
    scan("--inject" in sys.argv)
