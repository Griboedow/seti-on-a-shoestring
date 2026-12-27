"""Apply the fixed periods only to the reserved TESS sectors and original times."""

import numpy as np
import pandas as pd
from clocks import sample, score, vectors
from download import ROOT
from series import standardize


def execute(g, r, discovery):
    t, z = vectors(g, r.sign)
    p, e, w = r.period, r.epoch, r.width
    fit = score(t, z, p, e, w)
    if not fit:
        fit = {
            "period": p,
            "epoch": e,
            "width": w,
            "n": 0,
            "conjunctions": 0,
            "supported": 0,
            "score": np.nan,
            "fraction": np.nan,
        }
    transit = discovery.bjd
    dt = (transit - e + 0.5 * p) % p - 0.5 * p
    fit.update(tic=r.tic, sign=r.sign, dt_hours=24 * dt, gaia_match=abs(dt) <= w)
    events = []
    n, ok = sample(t, z, p, e, w)
    sky = g.background_z.to_numpy()
    fit["sky_score"] = sky[ok].sum() / max(1, np.sqrt(ok.sum()))
    for j in np.unique(n[ok]):
        m = ok & (n == j)
        a, b = z[m].sum(axis=0) / np.sqrt(m.sum())
        events.append(
            {
                "tic": r.tic,
                "sign": r.sign,
                "sector": g.sector.iloc[np.flatnonzero(m)[0]],
                "cycle": j,
                "predicted": e + p * j,
                "n": m.sum(),
                "large": a,
                "small": b,
                "sky": sky[m].sum() / np.sqrt(m.sum()),
                "support": (m.sum() >= 2 and min(a, b) >= 3),
                "large_rate": g.loc[m, "large_loss"].median(),
                "small_rate": g.loc[m, "small_loss"].median(),
            }
        )
    null = []
    for i in range(1000):
        q = score(t, z, p, e + p * i / 1000, w)
        if q and q["conjunctions"] >= 2:
            null.append(q["score"])
    fit["translations"] = len(null)
    fit["upper"] = (
        np.count_nonzero(np.array(null) >= fit["score"] - 1e-10) / len(null)
        if null and fit["conjunctions"] >= 2
        else np.nan
    )
    fit["passed"] = bool(
        fit["supported"] >= 2 and fit["score"] >= 5 and len(null) >= 500 and fit["upper"] < 0.01
    )
    return fit, events


def run():
    locked = pd.read_csv(ROOT / "locked.csv")
    sectors = pd.read_csv(ROOT / "sectors.csv")
    discovery = pd.concat(
        [pd.read_csv(ROOT.parent / k / "ranked.csv") for k in ("sky", "january")]
    ).set_index("source_id")
    raw = pd.read_csv(ROOT / "test.csv.gz")
    assert set(zip(raw.tic, raw.sector)) == set(
        zip(sectors.tic[sectors.test], sectors.sector[sectors.test])
    )
    data = standardize(raw)
    summary = []
    episodes = []
    for r in locked.itertuples():
        sid = int(sectors.source_id[sectors.tic == r.tic].iloc[0])
        a, b = execute(data[data.tic == r.tic], r, discovery.loc[sid])
        summary.append(a)
        episodes.extend(b)
    x = pd.DataFrame(summary)
    x.to_csv(ROOT / "validation.csv", index=False, float_format="%.14g")
    pd.DataFrame(episodes).to_csv(ROOT / "conjunctions.csv", index=False, float_format="%.14g")
    print(
        x[
            [
                "tic",
                "sign",
                "period",
                "width",
                "score",
                "supported",
                "conjunctions",
                "dt_hours",
                "gaia_match",
                "translations",
                "upper",
                "passed",
            ]
        ]
        .round(5)
        .to_string(index=False)
    )


if __name__ == "__main__":
    run()
