"""Forecast an inverted line and enumerate the conditional permutation reference."""

from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
TOLERANCE = np.array([0.4, np.log(1.5)])
N_SIM = 2048


class Forecast:
    def __init__(self, paired):
        # The array axes are scenario, epoch and observable (velocity, log peak flux).
        self.blue = np.stack((paired.v_B2, np.log(paired.flux_B2)), axis=-1)[None, :, :]
        self.red = np.stack((paired.v_R1, np.log(paired.flux_R1)), axis=-1)[None, :, :]
        self.cut = sum(paired.epoch <= 25)
        assert self.cut == 18 and len(paired) == 37
        one = np.ones(len(paired))
        clock = 2 * np.pi * paired.phase.to_numpy()
        time = np.column_stack((one, paired.years))
        optical = np.column_stack((one, np.sin(clock), np.cos(clock)))
        self.velocity = time @ np.linalg.pinv(time[: self.cut])
        self.flux = optical @ np.linalg.pinv(optical[: self.cut])
        self.parameters = np.linalg.pinv(time[: self.cut])
        # Each swap adds the cost difference of one disjoint pair, so the full
        # conditional reference can be evaluated by a small matrix product.
        self.flips = (np.arange(512)[:, None] >> np.arange(9)) & 1

    def models(self, red):
        train = red[:, : self.cut, :]
        src = self.blue[:, : self.cut, :]
        inv = (train[..., 0] + src[..., 0]) @ self.velocity.T - self.blue[..., 0]
        direct = (train[..., 0] - src[..., 0]) @ self.velocity.T + self.blue[..., 0]
        gain = (train[..., 1] - src[..., 1]).mean(axis=1, keepdims=True)
        forecast = np.stack((inv, self.blue[..., 1] + gain), axis=-1)
        trend = np.stack(
            (train[..., 0] @ self.velocity.T, train[..., 1] @ self.flux.T), axis=-1
        )
        return forecast, trend, direct

    def rank(self, obs, forecast, trend):
        def cost(y):
            return (
                (np.abs(y - forecast[:, :18]) / TOLERANCE)
                .sum(axis=-1)
                .reshape(len(y), 9, 2)
                .sum(axis=-1)
            )

        resid = (obs - trend)[:, :18]
        exchanged = resid.reshape(len(obs), 9, 2, 2)[:, :, ::-1, :].reshape(resid.shape)
        change = cost(trend[:, :18] + exchanged) - cost(obs[:, :18])
        return (change @ self.flips.T <= 1e-10).sum(axis=1)

    def test(self, red):
        forecast, trend, direct = self.models(red)
        obs = red[:, self.cut :]
        target = forecast[:, self.cut :]
        baseline = trend[:, self.cut :]
        errors = np.abs(obs - target)
        hit = errors <= TOLERANCE + 1e-12
        joint = hit.all(axis=2).sum(axis=1)
        mae = errors.mean(axis=1)
        ordinary = np.abs(obs - baseline).mean(axis=1)
        copied = np.abs(obs[..., 0] - direct[:, self.cut :]).mean(axis=1)
        rank = self.rank(obs, target, baseline)
        close = joint >= 0.75 * obs.shape[1]
        velocity = mae[:, 0] <= 0.8 * np.minimum(ordinary[:, 0], copied)
        flux = mae[:, 1] <= 0.8 * ordinary[:, 1]
        low_rank = rank <= 0.01 * len(self.flips)
        return pd.DataFrame(
            {
                "velocity_hits": hit[..., 0].sum(axis=1),
                "flux_hits": hit[..., 1].sum(axis=1),
                "joint_hits": joint,
                "velocity_mae": mae[:, 0],
                "trend_mae": ordinary[:, 0],
                "translation_mae": copied,
                "log_flux_mae": mae[:, 1],
                "optical_mae": ordinary[:, 1],
                "rank": rank,
                "p": rank / len(self.flips),
                "close": close,
                "velocity": velocity,
                "flux": flux,
                "low_rank": low_rank,
                "passed": close & velocity & flux & low_rank,
            }
        )


def recovery(model):
    rng = np.random.default_rng(62911)
    shape = (N_SIM, model.red.shape[1])
    z = rng.standard_normal((*shape, 2))
    iid = rng.integers(model.cut, size=shape)
    starts = rng.integers(model.cut, size=(shape[0], (shape[1] + 2) // 3))
    blocks = (
        starts.repeat(3, axis=1)[:, : shape[1]] + np.arange(shape[1]) % 3
    ) % model.cut
    forecast, trend, direct = model.models(model.red)
    residual = (model.red - trend)[0, : model.cut]
    ordinary = trend + residual[iid]
    cases = {}
    for v, f in [(0.05, 0.10), (0.20, 0.25), (0.40, 0.50)]:
        cases[f"inverse_{v:.2f}_{f:.2f}"] = forecast + [v, f] * z
    shifted = cases["inverse_0.05_0.10"].copy()
    shifted[..., 0] = direct + 0.05 * z[..., 0]
    cases["translation"] = shifted
    velocity_only = cases["inverse_0.05_0.10"].copy()
    velocity_only[..., 1] = ordinary[..., 1]
    cases["inverse_only"] = velocity_only
    cases["red_trends"] = ordinary
    cases["red_trends_blocks"] = trend + residual[blocks]
    results = []
    for case, data in cases.items():
        stats = model.test(data)
        counts = (
            stats[["close", "velocity", "flux", "low_rank", "passed"]].sum().to_dict()
        )
        results.append(dict(case=case, trials=len(stats), **counts))
    return pd.DataFrame(results)


def main():
    data = pd.read_csv(HERE / "water.csv", parse_dates=["date"])
    data["years"] = (data.date - data.date.min()).dt.days / 365.25
    pairs = (
        data[
            [
                "epoch",
                "date",
                "phase",
                "rms",
                "flux_B2",
                "flux_R1",
                "v_B2",
                "v_R1",
                "years",
            ]
        ]
        .dropna()
        .copy()
    )
    model = Forecast(pairs)
    results = model.test(model.red)
    target, trend, direct = model.models(model.red)
    intercept, slope = model.parameters @ (model.blue + model.red)[0, : model.cut, 0]
    gain = np.exp((model.red - model.blue)[0, : model.cut, 1].mean())
    results["sum_at_start"] = intercept
    results["sum_per_year"] = slope
    results["gain"] = gain
    pairs["prediction_v"] = target[0, :, 0]
    pairs["prediction_flux"] = np.exp(target[0, :, 1])
    pairs["trend_v"] = trend[0, :, 0]
    pairs["optical_flux"] = np.exp(trend[0, :, 1])
    pairs["translation_v"] = direct[0]
    pairs["joint"] = (np.abs(target - model.red) <= TOLERANCE + 1e-12).all(axis=2)[0]
    pairs["test"] = pairs.epoch > 25
    missing = data[data.flux_B2.notna() & data.flux_R1.isna()]
    for label, group in [("early", missing.epoch <= 25), ("late", missing.epoch > 25)]:
        active = missing.loc[group]
        results[label + "_missing"] = len(active)
        results[label + "_above_5rms"] = (gain * active.flux_B2 > 5 * active.rms).sum()
    print(results.T)
    sims = recovery(model)
    print(sims.to_string(index=False))
    for file, frame in [
        ("predictions", pairs),
        ("result", results),
        ("recovery", sims),
    ]:
        frame.to_csv(HERE / (file + ".csv"), index=False, float_format="%.10g")


if __name__ == "__main__":
    main()
