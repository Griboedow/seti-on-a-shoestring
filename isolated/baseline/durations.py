"""Inject finite-duration occultations into every contributing TESS exposure."""

from concurrent.futures import ProcessPoolExecutor
from types import SimpleNamespace

import numpy as np
import pandas as pd
from compare import ROOT, cutouts, endpoint, hours, measure

WIDTHS = (1, 2, 4, 6, 8, 12, 24, 48)
PHASES = (0.0, 0.25)


def fraction(hours_array, width_hours):
    """Mean of the height-one trapezoid over each 30-minute integration."""
    if width_hours <= 0:
        return np.zeros_like(hours_array, dtype=float)
    a = width_hours / 4

    def primitive(t):
        # Integrate each ramp only over its support to avoid loss of precision.
        rising = np.clip(t + 2 * a, 0, a)
        flat = np.clip(t + a, 0, 2 * a)
        falling = np.clip(t - a, 0, a)
        return rising**2 / (2 * a) + flat + falling - falling**2 / (2 * a)

    return 2 * (primitive(hours_array + 0.25) - primitive(hours_array - 0.25))


def trial(m, shape, r, shift, width, phase):
    t = r.tdb + shift
    weight = fraction((m["t"] - t) * 24 - phase * width, width)
    assert np.min(weight) >= -1.0e-10 and np.max(weight) <= 1 + 1.0e-10
    sample = {**m, "flux": m["flux"] - weight[:, None, None] * shape}
    j = np.argmin(abs(m["t"] - t))
    edge = 900 - 86400 * abs(m["t"][j] - t)
    a = measure.analyze(cutouts.extract(sample, t), t, r.rate)
    b, _ = hours.analyze(sample, r, shift)
    out = {
        "source_id": r.source_id,
        "shift": shift,
        "width": width,
        "phase": phase,
        "center_weight": weight[j],
    }
    for k, response in [("short", a), ("long", b)]:
        out[k] = endpoint(response, edge)
        out[k + "_status"] = response["status"]
        out[k + "_score"] = min(response.get("score", np.nan), response.get("sky_score", np.nan))
        out[k + "_loss"] = response.get("loss", np.nan)
    return out


def one(args):
    r, shifts = args
    with np.load(ROOT / f"s{r.sector}_{r.source_id}.npz", allow_pickle=False) as archive:
        m = dict(archive)
    m.update(x=m["x"].item(), y=m["y"].item(), url="")
    v, u = np.indices((21, 21))
    kernel = np.exp(-((u - m["x"]) ** 2 + (v - m["y"]) ** 2) / (2 * 0.9**2))
    shape = r.rate * kernel / kernel.sum()
    out = []
    for shift in shifts:
        out.append(trial(m, shape, r, shift, 0, 0.0))
        for width in WIDTHS:
            for phase in PHASES:
                out.append(trial(m, shape, r, shift, width, phase))
    print(r.source_id, len(out), flush=True)
    return out


def summary(q):
    rows = []
    for (width, phase), g in q.groupby(["width", "phase"]):
        assert len(g) == 92
        gain = g.long & ~g.short
        loss = ~g.long & g.short
        by_star = g.groupby("source_id")[["short", "long"]].sum()
        rows.append(
            {
                "width": width,
                "phase": phase,
                "short": g.short.sum(),
                "long": g.long.sum(),
                "both": (g.long & g.short).sum(),
                "long_only": gain.sum(),
                "short_only": loss.sum(),
                "stars_with_gain": g.loc[gain, "source_id"].nunique(),
                "stars_net_gain": (by_star.long > by_star.short).sum(),
                "stars_net_loss": (by_star.long < by_star.short).sum(),
            }
        )
    return pd.DataFrame(rows)


def run():
    paired = pd.read_csv(ROOT / "equal.csv")
    off = paired[paired["shift"] != 0]
    scores = pd.read_csv(ROOT / "windows.csv")
    targets = pd.read_csv(ROOT / "ranked.csv")
    jobs = []
    for r in targets.itertuples():
        rate = scores.loc[scores.source_id == r.source_id, "rate"].unique().item()
        target = SimpleNamespace(tdb=r.tdb, sector=r.sector, rate=rate, source_id=r.source_id)
        jobs.append((target, off.loc[off.source_id == r.source_id, "shift"].tolist()))
    with ProcessPoolExecutor(max_workers=4) as pool:
        q = pd.DataFrame([row for group in pool.map(one, jobs) for row in group])
    assert len(q) == 92 * 17
    counts = summary(q)
    print(counts.to_string(index=False), flush=True)
    q.to_csv(ROOT / "durations.csv", index=False, float_format="%.14g")
    counts.to_csv(ROOT / "duration_counts.csv", index=False)


if __name__ == "__main__":
    run()
