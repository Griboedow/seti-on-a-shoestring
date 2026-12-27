"""One injected eclipse at a time, with the original Gaia/TESS image endpoint."""

import sys
import time

import numpy as np
import pandas as pd
from pack import BLOCK, OLD, ROOT, SEPARATIONS, controls, read

sys.path.insert(0, str(OLD))
from compare import endpoint
from durations import fraction
from measure import fit

MODELS = [(0, 0.0, 0.0)] + [
    (day, phase, scale) for day in range(2, 7) for phase in (0.0, 0.25) for scale in (1.0, 0.25)
]
STAGES = ("edge", "gap", "quality", "pixels", "usable")


def coverage(r, m, shift, hours, valid):
    t = m["t"]
    dt = (t - r.tdb - shift) * 24
    j = np.nanargmin(abs(dt))
    edge = 900 - abs(dt[j]) * 3600
    assert edge >= 3 and m["present"][j] and m["quality"][j] == 0 and valid[j]
    row = {
        "source_id": r.source_id,
        "sector": r.sector,
        "shift": shift,
        "hours": hours,
        "index": j,
        "edge": edge,
    }
    sides = []
    for direction, key in [(-1, "before"), (1, "after")]:
        lag = direction * dt
        choose = (lag >= hours) & (lag <= hours + BLOCK)
        assert np.all(m["present"][choose])
        clean = choose & (m["quality"] == 0)
        use = clean & valid
        # The nominal grid extends the central cadence across internal gaps.
        nominal = lag[j] + np.arange(0, 300) * 0.5
        possible = (
            (nominal >= hours) & (nominal <= hours + BLOCK) & (nominal <= np.nanmax(lag) + 1.0e-3)
        )
        counts = [int(possible.sum()), int(choose.sum()), int(clean.sum()), int(use.sum())]
        failure = "usable"
        if counts[-1] < 8:
            failure = next(reason for n, reason in zip(counts, STAGES) if n < 8)
        row.update({key + "_" + k: n for k, n in zip(("possible", "raw", "clean", "used"), counts)})
        row[key + "_status"] = failure
        sides.append(np.flatnonzero(use))
    row["status"] = min(row["before_status"], row["after_status"], key=STAGES.index)
    return row, j, sides, dt


def evaluate(images, errors, valid, coords, nleft, edge):
    """Refit both skies to the injected pixels. The old helper expects center key 6."""
    x, y, r = coords
    ref = np.median(images[1:], axis=0)
    gy, gx = np.gradient(ref)
    design = np.stack([np.ones_like(x), x, y, ref - np.nanmedian(ref), gx, gy], axis=-1)
    good = np.isfinite(design).all(axis=2) & valid[0]
    bg = good & (r > 3) & (r < 9.5)
    fail = {"fit": False, "hit": False}
    if bg.sum() < 100 or not good[r <= 2].all():
        return fail
    rows = [6, *range(10, 9 + len(images))]
    data = {i: (f, e, mask) for i, f, e, mask in zip(rows, images, errors, valid, strict=True)}
    sides = (rows[1 : nleft + 1], rows[nleft + 1 :])
    context = (x, y, r, data, sides, good, ref, design, bg)
    # No extra central injection. All event-bearing pixels were already modified.
    try:
        full = fit(context, True, 0.0)
        plane = fit(context, False, 0.0)
    except np.linalg.LinAlgError:
        return fail
    if full is None or plane is None:
        return fail
    score = min(full["score"], plane["score"])
    hit = endpoint({"status": "usable", "pass": score >= 5, **full}, edge)
    return {
        "fit": True,
        "hit": hit,
        "score": score,
        "full": full["score"],
        "plane": plane["score"],
        "loss": full["loss"],
        "offset": full["offset"],
        "field_n": full["field_n"],
        "field_hits": full["field_hits"],
    }


def simulate(r, shifts):
    m = read(r)
    v, u = np.indices((21, 21))
    x, y = u - m["x"], v - m["y"]
    rad = np.hypot(x, y)
    kernel = np.exp(-(rad**2) / (2 * 0.9**2))
    color = r.bp_rp
    mag = (
        r.phot_g_mean_mag
        - 0.00522555 * color**3
        + 0.0891337 * color**2
        - 0.633923 * color
        + 0.0324473
    )
    rate = r.g_loss * 10 ** (0.4 * (20.44 - mag))
    psf = rate * kernel / kernel.sum()
    valid = np.isfinite(m["flux"]) & np.isfinite(m["err"]) & (m["err"] > 0)
    usable = valid[:, rad <= 3].all(axis=1)
    for shift in shifts:
        for h in SEPARATIONS:
            log, j, (before, after), dt = coverage(r, m, shift, h, usable)
            records = []
            base = {"source_id": r.source_id, "shift": shift, "hours": h}
            if log["status"] != "usable":
                for day, phase, depth in MODELS:
                    records.append(
                        dict(**base, days=day, phase=phase, scale=depth, fit=False, hit=False)
                    )
                yield log, records
                continue
            idx = np.r_[j, before, after]
            images = m["flux"][idx].astype(float)
            errors = m["err"][idx].astype(float)
            keep = valid[idx]
            images[~keep] = np.nan
            memo = {}
            for day, phase, depth in MODELS:
                width = day * 24
                weight = fraction(dt[idx] - width * phase, width)
                key = (depth * weight).tobytes()
                if key not in memo:
                    simulated = images - psf * (depth * weight[:, None, None])
                    memo[key] = evaluate(
                        simulated, errors, keep, (x, y, rad), len(before), log["edge"]
                    )
                row = dict(
                    **base,
                    days=day,
                    phase=phase,
                    scale=depth,
                    center=weight[0],
                    left=np.median(weight[1 : 1 + len(before)]),
                    right=np.median(weight[1 + len(before) :]),
                    **memo[key],
                )
                records.append(row)
            yield log, records


def main():
    c = controls()
    logs = []
    records = []
    start = time.monotonic()
    for r in pd.read_csv(OLD / "ranked.csv").itertuples():
        for log, group in simulate(r, c.loc[c.source_id == r.source_id, "shift"]):
            logs.append(log)
            records.extend(group)
        print(r.source_id, len(records), round(time.monotonic() - start, 1), flush=True)
    cov = pd.DataFrame(logs)
    cov.to_csv(ROOT / "coverage.csv", index=False, float_format="%.14g")
    trials = pd.DataFrame(records)
    trials.to_csv(
        ROOT / "trials.csv.gz",
        index=False,
        float_format="%.14g",
        compression={"method": "gzip", "mtime": 0},
    )
    print(pd.crosstab(cov.hours, cov.status))
    print(trials.groupby(["days", "phase", "scale", "hours"]).hit.sum().unstack())


if __name__ == "__main__":
    main()
