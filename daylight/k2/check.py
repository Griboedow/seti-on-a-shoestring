"""Transfer frozen K2 timings to DR24. Run only after recording nominations."""

import numpy as np
import pandas as pd
from acquire import OLD, ROOT, SCR
from prepare import START
from search import SIDE, WIDTHS, grid, load, passes

DEPTH = [0.0, 0.03, 0.05, 0.1, 0.3]
SHIFTS = [0] + [s * i for i in range(6, 21) for s in (-1, 1)]


def palomar(d):
    visits = pd.read_csv(OLD / "visits.csv.gz")
    visits = visits[(visits.campaign == 17) & visits.epic.isin(d.epic)]
    visits.groupby("state").size().rename("rows").reset_index().to_csv(
        ROOT / "visit_flow.csv", index=False
    )
    obs = visits[visits.state == "used"].copy()
    keep = ["oid", "median", "sigma", "distance"]
    obs = obs.merge(pd.read_csv(OLD / "objects.csv.gz")[keep], on="oid", validate="m:1")
    obs = obs.merge(
        pd.read_csv(OLD / "detections.csv.gz"),
        on=["epic", "campaign", "oid", "hmjd"],
        validate="1:1",
    )
    cols = ["pid", "expid", "obsjd", "fid"]
    obs = obs.merge(pd.read_csv(OLD / "frames.csv.gz")[cols], on="pid", validate="m:1")
    assert len(obs) == (visits.state == "used").sum()
    assert not obs.duplicated(["epic", "expid"]).any()
    assert (obs["flags"] == 0).all()
    obs["flux"] = 10 ** (-0.4 * (obs.mag - obs["median"]))
    obs["noise"] = np.maximum(0.01, np.maximum(obs.sigma, np.log(10) / 2.5 * obs.flux * obs.err))
    obs["night"] = np.floor(obs.obsjd - 2400001).astype(int)
    obs["i"] = obs.epic.map(pd.Series(d.index, index=d.epic))
    return obs.sort_values(["epic", "bkjd"])


def sparse(obs, w, shape):
    """Expand each ground observation into the few boxes containing it."""
    u = np.floor((obs.bkjd.to_numpy() - START) * 4).astype(int) - SIDE
    i, j = np.nonzero(((u[:, None] - np.arange(w)) >= 0) & ((u[:, None] - np.arange(w)) < shape[1]))
    a = obs.iloc[i][["i", "flux", "noise", "night"]].copy()
    a["j"] = u[i] - j
    a["index"] = a.i * shape[1] + a.j
    return a.reset_index(drop=True)


def sensitivity(obs, g, w):
    covered = g["covered"].ravel()
    q = sparse(obs, w, g["covered"].shape)
    q = q[covered[q["index"]]].copy()
    nights = q.groupby("index").night.nunique()
    rows = []
    for depth in DEPTH:
        accepted = passes(g, depth)
        k2 = (depth + (1 - depth) * g["loss"]).ravel()
        q["loss"] = 1 - (1 - depth) * q.flux
        q["z"] = q.loss / q.noise
        a = q.groupby("index")[["loss", "z"]].median()
        support = (q.groupby(["index", "night"]).z.median() >= 3).groupby(level=0).sum()
        idx = a.index.to_numpy()
        valid = accepted.ravel()[idx]
        match = valid & (a.loss >= 0.5 * k2[idx]) & (a.loss <= 2 * k2[idx]) & (a.z >= 3)
        daily = q.groupby(["index", "night"])[["loss", "z"]].median()
        supports = ((daily.loss >= 0.05) & (daily.z >= 3)).groupby(level=0).sum()
        candidate = (supports >= 2) & (a.loss >= 0.05)
        halves = depth + (1 - depth) * g["edge"].ravel()[idx]
        persistent = depth + (1 - depth) * g["persistent"].ravel()[idx]
        reverse = (
            candidate
            & (k2[idx] >= 0.5 * a.loss)
            & (halves >= 0.5 * k2[idx])
            & (persistent >= 0.5 * k2[idx])
        )
        rows.append(
            {
                "days": w / 4,
                "depth": depth,
                "reverse_trial": candidate.sum(),
                "reverse_pass": reverse.sum(),
                "possible": len(covered),
                "covered": int(covered.sum()),
                "k2": int(accepted.sum()),
                "ground": len(a),
                "two_nights": int((nights >= 2).sum()),
                "k2_with_ground": int(valid.sum()),
                "provisional": int(match.sum()),
                "strong": int((match & (support >= 2)).sum()),
                "stars": q.i.nunique(),
                "stars_two": np.unique(nights.index[nights >= 2] // accepted.shape[1]).size,
            }
        )
    return rows


def compare(rows, obs):
    out = []
    for r in rows.itertuples():
        star = obs[obs.epic == r.epic]
        for shift in SHIFTS:
            start = r.start + shift
            q = star[(star.bkjd >= start) & (star.bkjd < start + r.days)].copy()
            q["loss"] = r.sign * (1 - q.flux)
            q["z"] = q.loss / q.noise
            loss = q.loss.median() if len(q) else np.nan
            significance = q.z.median() if len(q) else np.nan
            n = (q.groupby("night").z.median() >= 3).sum()
            hit = bool(significance >= 3 and 0.5 * r.loss <= loss <= 2 * r.loss)
            out.append(
                {
                    "epic": r.epic,
                    "sign": r.sign,
                    "start": r.start,
                    "days": r.days,
                    "k2": r.loss,
                    "shift": shift,
                    "n": len(q),
                    "nights": q.night.nunique(),
                    "ztf": loss,
                    "z": significance,
                    "supported": n,
                    "match": hit,
                    "strong": hit and n >= 2,
                }
            )
    names = [
        "epic",
        "sign",
        "start",
        "days",
        "k2",
        "shift",
        "n",
        "nights",
        "ztf",
        "z",
        "supported",
        "match",
        "strong",
    ]
    return pd.DataFrame(out, columns=names)


def main():
    d, a = load()
    obs = palomar(d)
    events = pd.read_csv(ROOT / "nominations.csv")
    outcomes = compare(events, obs)
    outcomes.to_csv(ROOT / "timing.csv", index=False)
    print(outcomes[outcomes["shift"] == 0].head(12).to_string(index=False), flush=True)
    stats = []
    rejected = []
    for w in WIDTHS:
        # Cached search grid and recomputation are interchangeable.
        path = SCR / f"grid{w}.npz"
        g = dict(np.load(path)) if path.exists() else grid(d, a, w)
        sustained = g["covered"] & (g["loss"] >= 0.03) & (g["loss"] >= 5 * g["err"])
        sustained &= (g["edge"] >= 0.5 * g["loss"]) & (g["persistent"] >= 0.5 * g["loss"])
        for i, j in zip(*np.nonzero(sustained)):
            rejected.append(
                {
                    "epic": int(d.epic.iloc[i]),
                    "sign": 1,
                    "start": START + (SIDE + j) / 4,
                    "days": w / 4,
                    "loss": g["loss"][i, j],
                }
            )
        stats.extend(sensitivity(obs, g, w))
    controls = compare(pd.DataFrame(rejected), obs)
    controls.to_csv(ROOT / "rejected.csv", index=False)
    print(controls[controls["shift"] == 0].to_string(index=False), flush=True)
    report = pd.DataFrame(stats)
    report.to_csv(ROOT / "recovery.csv", index=False)
    print(report.to_string(index=False), flush=True)


if __name__ == "__main__":
    main()
