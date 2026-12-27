"""Only run after locking ground periods. Compare the three independent time scales."""

import numpy as np
import pandas as pd
from acquire import ROOT, STARS
from astropy.time import Time
from periods import lightcurve, phase

PAIRS = {256299188: ("january", 2258964167029150208), 229944268: ("sky", 2251955536316460160)}


def counterpart(tic):
    directory, source = PAIRS[tic]
    folder = ROOT.parent / directory
    obs = pd.read_csv(folder / "ranked.csv").set_index("source_id").loc[source]
    frame = pd.read_csv(folder / "images.csv")
    match = frame[(frame.source_id == source) & (frame["shift"] == 0) & (frame.offset == 0)]
    assert len(match) == 1
    row = match.iloc[0]
    assert row.transit_id == obs.transit_id and row.quality == 0
    gaia = Time(2455197.5, obs.g_obs_time, format="jd", scale="tcb").tdb.jd
    assert abs(gaia - 2457000 - obs.bjd) < 1.0e-8
    # The nearly simultaneous telescope correction differs negligibly
    # across a single 30-minute integration.
    corr = obs.bjd - obs.tdb
    lo, hi = row.start + 2457000 + corr, row.end + 2457000 + corr
    assert lo <= gaia <= hi
    repeat = pd.read_csv(ROOT.parent / "repeat/locked.csv")
    f = repeat[(repeat.tic == tic) & (repeat.sign == 1) & (repeat["rank"] == 1)]
    assert len(f) == 1
    t = f.iloc[0]
    return {
        "tic": tic,
        "source": source,
        "transit": int(obs.transit_id),
        "gaia": gaia,
        "gaia_loss": obs.g_loss,
        "sector": int(obs.sector),
        "frame": int(row["index"]),
        "start": lo,
        "end": hi,
        "frame_mid": (lo + hi) / 2,
        "tess_period": t.period,
        "tess_epoch": 2457000 + t.epoch,
        "tess_width": t.width,
    }


def projected(d, clock):
    k = round((d - clock.epoch) / clock.period)
    nominal = clock.epoch + k * clock.period
    delta = d - nominal
    return {
        "time": d,
        "k": k,
        "predicted": nominal,
        "hours": 24 * delta,
        "half_widths": 2 * delta / clock.duration,
        "inside": abs(delta) <= clock.duration / 2,
    }


def for_star(tic):
    x = counterpart(tic)
    clocks = pd.read_csv(ROOT / f"forecast_{tic}.csv")
    tests, checks, points = [], [], []
    for _, c in clocks.iterrows():
        for key in ["gaia", "frame_mid", "tess_epoch"]:
            tests.append(
                dict(
                    tic=tic,
                    rank=int(c["rank"]),
                    measurement=key,
                    period=c.period,
                    **projected(x[key], c),
                )
            )
    main = clocks.iloc[0]
    other = pd.read_csv(ROOT / "secondary.csv").set_index("tic").loc[tic]
    q = lightcurve(tic)
    t = q.bjd.to_numpy()
    a, b = phase(t, main.period, main.epoch), phase(t, other.period, other.epoch)
    ma = abs(a) <= main.duration / 2
    mb = abs(b) <= other.duration / 2
    off = ~(ma | mb)
    n = np.rint((t - main.epoch) / main.period).astype(int)
    # Check whether the image position shifts at minimum. Use the same
    # object's nearest 80 control epochs outside both eclipse windows.
    ra, dec = STARS[tic]
    pos = np.column_stack([(q.ra - ra) * np.cos(np.deg2rad(dec)), q.dec - dec]) * 3600
    loss = q.loss.to_numpy()
    sn = loss / q.noise.to_numpy()
    band = q.band.to_numpy()
    night = q.night.to_numpy()
    oid = q.oid.to_numpy()
    exp = q.expid.to_numpy()
    for name, keep, delta in [("primary", ma, a), ("secondary", mb, b)]:
        motion = np.full((len(q), 2), np.nan)
        for i in np.flatnonzero(keep):
            pairs = np.flatnonzero(off & (oid == oid[i]))
            near = pairs[np.argsort(abs(t[pairs] - t[i]))[:80]]
            assert len(near) >= 10
            motion[i] = pos[i] - np.median(pos[near], axis=0)
            points.append(
                {
                    "tic": tic,
                    "event": name,
                    "band": band[i],
                    "expid": exp[i],
                    "bjd": t[i],
                    "cycle": n[i],
                    "hours": 24 * delta[i],
                    "loss": loss[i],
                    "score": sn[i],
                    "east": motion[i, 0],
                    "north": motion[i, 1],
                }
            )
        for color in ["both", "g", "r"]:
            subset = (band == color) if color != "both" else np.ones(len(q), bool)
            w = subset & keep
            sig = w & (loss >= 0.03) & (sn >= 3)
            center = np.median(motion[w], axis=0)
            row = {
                "tic": tic,
                "event": name,
                "band": color,
                "n": int(w.sum()),
                "n_deep": int(sig.sum()),
                "nights": len(np.unique(night[sig])),
                "cycles": len(np.unique(n[sig])),
                "median": float(np.median(loss[w])),
                "outside": float(np.median(loss[subset & off])),
                "radial": float(np.hypot(*center)),
                "east": center[0],
                "north": center[1],
            }
            for value, sign in enumerate(["even", "odd"]):
                m = w & (n % 2 == value)
                row[sign + "_n"] = int(m.sum())
                row[sign + "_median"] = float(np.median(loss[m])) if m.any() else np.nan
            checks.append(row)
    return x, tests, checks, points


if __name__ == "__main__":
    for parts, name in zip(
        zip(*(for_star(tic) for tic in STARS)),
        ["counterparts", "test", "controls", "eclipse_points"],
    ):
        tab = (
            pd.DataFrame(parts)
            if name == "counterparts"
            else pd.DataFrame([r for part in parts for r in part])
        )
        tab.to_csv(ROOT / f"{name}.csv", index=False)
        if name == "controls":
            print(tab.round(4).to_string(index=False))
        if name == "test":
            print(tab.query("rank==1").round(6).to_string(index=False))
