"""Reapply S/N exclusions and timing noise to the three sensitive receiver pairs."""

from collections import defaultdict
from functools import lru_cache

import numpy as np
import pandas as pd

from model import BETA, DAYS, NPHASE, amplitude, lens, random
from search import HERE, N_SHUFFLE, Check, halves, observations, pairings
from snr import SENSITIVE

PERIODS = (120, 180, 240, 365.25, 480, 720)
STRENGTH = (0, 0.5, 1, 2, 4)
THRESHOLD = 0.05 / 42


@lru_cache(maxsize=10)
def permute(index, lengths):
    rng = random(index, 0)
    return np.hstack([pairings(n, 4, rng) for n in lengths])


def prune(obs, index, keep, dm, flux):
    """Batch trials which left the same visits or block counts."""
    ok = np.zeros(len(dm), bool)
    eligible = np.zeros(len(dm), bool)
    masks = defaultdict(list)
    for i, mask in enumerate(keep):
        if mask.sum() >= 36:
            masks[mask.tobytes()].append(i)
    tests = defaultdict(list)
    for trials in masks.values():
        mask = keep[trials[0]]
        reduced = {
            k: v[:, mask] if isinstance(v, np.ndarray) else v for k, v in obs.items()
        }
        sizes = tuple(map(len, halves(reduced["mjd"])))
        if min(sizes) < 16:
            continue
        eligible[trials] = True
        obj = Check(reduced, index, shuffles=False)
        rho, agree, dot = obj.matrices(dm[trials][:, :, mask], flux[trials][:, :, mask])
        score = rho.mean(axis=-1).min(axis=1)
        good = (
            (score >= 0.25)
            & (rho.min(axis=(1, 2)) > 0)
            & (agree.min(axis=-1) > 0)
            & (agree.mean(axis=-1) >= 0.2)
        )
        for j in np.flatnonzero(good):
            tests[sizes].append((trials[j], score[j], dot[j]))
    for lengths, group in tests.items():
        perm = permute(index, lengths)
        for first in range(0, len(group), 64):
            selected, obs_score, dots = zip(*group[first : first + 64], strict=True)
            z = (np.vstack(dots) @ perm.T).reshape(-1, 2, N_SHUFFLE).min(axis=1)
            p = ((z >= np.array(obs_score)[:, None] - 1e-12).sum(axis=1) + 1) / (
                N_SHUFFLE + 1
            )
            ok[list(selected)] = p <= THRESHOLD
    return ok, eligible


def run():
    data = pd.read_csv(HERE / "snr.csv.gz")
    rows = []
    common = {}
    for index, obs in enumerate(observations()):
        key = (obs["star"], obs["pair"])
        if key not in SENSITIVE:
            continue
        selected = data[(data.star == key[0]) & (data.pair == key[1])]
        np.testing.assert_array_equal(
            selected[["0_mjd", "1_mjd"]].to_numpy().T, obs["mjd"]
        )
        snr = selected[["0_snr", "1_snr"]].to_numpy().T
        check = Check(obs, index)
        for mode in (0, 1):
            if mode:
                phase = np.random.default_rng(247091).uniform(0, 2 * np.pi, 256)
                frequency = 820
            else:
                phase = random(index, 2).uniform(0, 2 * np.pi, NPHASE)
                frequency = obs["nominal"]
            noise = np.random.default_rng([247092, index, mode]).normal(
                size=(len(phase), *obs["mjd"].shape)
            )
            for days in PERIODS if mode else (DAYS,):
                print(key, "common" if mode else "individual", days, flush=True)
                change, x, q = lens(dict(obs, nominal=frequency), phase, days)
                cosine = np.cos(x)
                for gamma in STRENGTH:
                    gain = (
                        np.exp(-gamma * q * (1 - cosine)) / (1 + BETA * q * cosine)
                    ).mean(axis=-1)
                    keep = (snr * gain >= 25).all(axis=1)
                    err = obs["sigma"] * np.sqrt(np.maximum(gain ** (-2) - 1, 0))
                    dm = obs["dm"] + change + err * noise
                    flux = np.log(gain) + np.log(obs["flux"])
                    detected, eligible = prune(obs, index, keep, dm, flux)
                    if mode:
                        common[(*key, days, gamma)] = (detected, eligible)
                    out = {
                        "star": key[0],
                        "pair": key[1],
                        "common": mode,
                        "days": days,
                        "reference": frequency,
                        "amplitude": amplitude(frequency) * (days / DAYS) ** 2,
                        "gamma": gamma,
                        "trials": len(dm),
                        "mean_kept": keep.mean(),
                        "eligible": eligible.sum(),
                        "pass": detected.sum(),
                    }
                    if not mode:
                        out["noise_only"] = check.evaluate(dm, flux, THRESHOLD)[
                            "pass"
                        ].sum()
                    rows.append(out)
    for days in PERIODS:
        for gamma in STRENGTH:
            a, allowed_a = common[("B1937+21", "A1500", days, gamma)]
            b, allowed_b = common[("B1937+21", "G820", days, gamma)]
            rows.append(
                {
                    "star": "B1937+21",
                    "pair": "joint",
                    "common": 1,
                    "days": days,
                    "reference": 820,
                    "amplitude": amplitude(820) * (days / DAYS) ** 2,
                    "gamma": gamma,
                    "trials": len(a),
                    "eligible": (allowed_a & allowed_b).sum(),
                    "pass": (a & b).sum(),
                }
            )
    pd.DataFrame(rows).to_csv(
        HERE / "visibility.csv", index=False, float_format="%.10g"
    )


if __name__ == "__main__":
    run()
