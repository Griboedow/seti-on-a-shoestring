"""Fit an exploratory moving fringe on outer V samples, then freeze it for other Stokes."""

import json
import sys
from itertools import islice

import numpy as np
import pandas as pd
from scipy.optimize import minimize

from controls import amplitude
from inputs import FILES, HERE, load, source

DURATION = {"UHF": 1941.223, "S": 1974.458}
OUTER = np.r_[0:16, 48:64]


def read(band, stokes):
    _center, digest = FILES[band]
    file = source(14043008, band + "-band_PTUSE_MKT.dat", digest)
    size = 1024 * (512 + 1) + 1
    cols = tuple(3 + "IQUV".index(s) for s in stokes)
    with file.open("rb") as raw:
        values = np.loadtxt(islice(raw, size), usecols=cols)
    d = load(band)
    return values.reshape(1024, 512, len(cols))[d["index"]]


class Observation:
    def __init__(self, band, values):
        self.band = band
        self.d = load(band)
        self.freq = self.d["freq"] / 1000
        self.central = np.mean(self.freq)
        self.native_time = ((np.arange(512) + 0.5) / 512 - 0.5) * DURATION[band] / 1000
        self.time = self.native_time.reshape(64, 8).mean(axis=1)
        self.sigma = 1.4826 * np.median(
            abs(values - np.median(values, axis=1)[:, None]), axis=1
        )
        assert np.all(np.isfinite(self.sigma) & (self.sigma > 0))
        x = (self.freq - self.central) / np.std(self.freq)
        self.cubic = np.linalg.qr(np.polynomial.polynomial.polyvander(x, 3))[0]
        self.y = self.preprocess(values.T / self.sigma)

    def preprocess(self, y):
        # Remove a cubic in whitened units and the time mean in outer quarters.
        z = y.reshape(64, 8, -1).mean(axis=1)
        z = z - (z @ self.cubic) @ self.cubic.T
        return z - z[OUTER].mean(axis=0)

    def phase(self, params, phase_only=False, native=False):
        a, b, c = params
        x = self.native_time if native else self.time
        rate = self.central if phase_only else self.freq
        return 2 * np.pi * (a * self.freq + (b * x + c * x * x)[:, None] * rate)

    def coefficient(self, params, phase_only=False):
        phase = self.phase(params, phase_only)
        return np.mean(self.y * np.exp(-1j * phase), axis=1)

    def fit_component(self, params, phase_only=False):
        phase = self.phase(params, phase_only, native=True)
        wave = np.cos(phase), np.sin(phase)
        design = np.array([self.preprocess(q)[OUTER].ravel() for q in wave]).T
        data = self.y[OUTER].ravel()
        coeff = np.linalg.lstsq(design, data, rcond=None)[0]
        fitted = design @ coeff
        pred = (coeff[0] * wave[0] + coeff[1] * wave[1]) * self.sigma
        center = FILES[self.band][0]
        gates = [
            pred[k - 16 : k + 16].mean(axis=0)
            for k in (center - 128, center, center + 128)
        ]
        delta = gates[1] - 0.5 * (gates[0] + gates[2])
        amp = amplitude(self.d, self.d["v"])
        return {
            "cos": coeff[0],
            "sin": coeff[1],
            "outer_power": (fitted @ fitted) / (data @ data),
            "observed": amp,
            "predicted": amplitude(self.d, delta),
            "remainder": amplitude(self.d, self.d["v"] - delta),
        }

    def lookup(self):
        # Interpolate this grid in the coarse step only. Final fits use channel centers.
        delays = np.arange(3601) * 0.005 + 35.0
        return (
            self.y[OUTER] @ np.exp(-2j * np.pi * self.freq[:, None] * delays[None, :])
        ) / len(self.freq)


def loss(params, obs, phase_only):
    return -sum(abs(s.coefficient(params, phase_only)[OUTER].mean()) ** 2 for s in obs)


def estimate(obs, lookup, linear, phase_only):
    grid = np.stack(
        np.meshgrid(
            np.linspace(42, 46, 41),
            np.linspace(-3, 0, 61),
            [0] if linear else np.linspace(-2, 2, 41),
            indexing="ij",
        ),
        axis=-1,
    ).reshape(-1, 3)
    scores = np.zeros(len(grid))
    for k in range(0, len(scores), 4096):
        params = grid[k : k + 4096, None, :]
        for s, z in zip(obs, lookup, strict=True):
            x = s.time[OUTER]
            extra = params[:, :, 1] * x + params[:, :, 2] * x * x
            a = params[:, :, 0]
            if phase_only:
                v = z[:, np.rint((a[:, 0] - 35) * 200).astype(int)].T
                v = v * np.exp(-2j * np.pi * extra * s.central)
            else:
                point = (a + extra - 35) * 200
                i = point.astype(int)
                j = np.arange(len(x))
                v = z[j, i] + (point - i) * (z[j, i + 1] - z[j, i])
            scores[k : k + len(params)] += abs(v.mean(axis=1)) ** 2
    bounds = [(42, 46), (-3, 0), (0, 0) if linear else (-2, 2)]
    candidates = np.argsort(scores)[-3:]
    fits = [
        minimize(
            loss,
            grid[k],
            args=(obs, phase_only),
            method="L-BFGS-B",
            bounds=bounds,
            options={"ftol": 1e-14, "gtol": 1e-10},
        )
        for k in candidates
    ]
    return min(fits, key=lambda fit: fit.fun)


def fit():
    obs = [Observation(name, read(name, "V")[:, :, 0]) for name in FILES]
    lookup = [s.lookup() for s in obs]
    rows = []
    for mode in ("linear", "phase_only", "quadratic"):
        phase_only = mode == "phase_only"
        result = estimate(obs, lookup, mode == "linear", phase_only)
        params = result.x
        print(mode, params, -result.fun)
        for s in obs:
            row = dict(
                model=mode,
                band=s.band,
                a=params[0],
                b=params[1],
                c=params[2],
                power=-result.fun,
                **s.fit_component(params, phase_only),
            )
            rows.append(row)
    data = pd.DataFrame(rows)
    print(data.to_string(index=False))
    data.to_csv(HERE / "background.csv", index=False, float_format="%.10g")
    (HERE / "trajectory.json").write_text(json.dumps(params.tolist(), indent=2) + "\n")


def check():
    params = np.array(json.loads((HERE / "trajectory.json").read_text()))
    results = []
    track = []
    offsets = np.arange(5, 85, 0.5)
    offsets = np.r_[-offsets, offsets]
    offsets = offsets[params[0] + offsets > 5]
    for name in FILES:
        values = read(name, "IQUV")
        for k, stokes in enumerate("IQUV"):
            s = Observation(name, values[:, :, k])
            modulated = s.y * np.exp(-1j * s.phase(params))
            z = modulated.mean(axis=1)
            for x, v in zip(s.time, z, strict=True):
                track.append([name, stokes, x * 1000, v.real, v.imag])
            control = modulated.mean(axis=0)
            early = z[:16].mean()
            late = z[-16:].mean()
            unit = np.conj(early) / abs(early)
            signed = (late * unit).real
            shifts = np.exp(-2j * np.pi * s.freq[:, None] * offsets)
            a = modulated[:16].mean(axis=0) @ shifts / len(control)
            b = modulated[-16:].mean(axis=0) @ shifts / len(control)
            rank = 1 + np.count_nonzero((b * np.conj(a) / abs(a)).real >= signed)
            results.append(
                [
                    name,
                    stokes,
                    abs(early),
                    np.angle(early, deg=True),
                    abs(late),
                    np.angle(late, deg=True),
                    signed,
                    rank,
                    len(offsets) + 1,
                ]
            )
    table = pd.DataFrame(
        results,
        columns=[
            "band",
            "stokes",
            "early",
            "early_phase",
            "late",
            "late_phase",
            "along_early",
            "rank",
            "total",
        ],
    )
    table.to_csv(HERE / "diagnostic.csv", index=False, float_format="%.9g")
    print(table.to_string(index=False))
    pd.DataFrame(track, columns=["band", "stokes", "seconds", "real", "imag"]).to_csv(
        HERE / "motion.csv", index=False, float_format="%.9g"
    )


if __name__ == "__main__":
    {"fit": fit, "check": check}[sys.argv[1]]()
