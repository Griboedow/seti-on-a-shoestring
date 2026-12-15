"""Calibrate unknown continuous start times, then test the fixed 720 s prediction."""
import sys

import numpy as np
import pandas as pd

from model import AXES, GRID, SECTORS, evaluate, preference
from source import (HERE, AUX, DESIGN, CALIBRATED, FINAL, controls, pin, prepare,
                    record, table)


def settings():
    for d in (.005, .01, .02, .04, .08):
        yield "arrival", d, 0
    yield "paired", .02, 0
    for ppm in (-10, -2, 2, 10):
        yield "drift", .02, ppm
    for d in (.02, .08):
        yield "camera", d, 0
    yield "frames", .04, 0
    yield "white", 0., 0
    yield "periodic", .04, 0


def origin(mode, i):
    return 20*i+(0. if mode == "paired" else np.random.default_rng([91174, i]).uniform(0, 20))


def closed(t, bits, mode):
    half = t % 6//3
    frame = t//6
    decision = bits[t//36+1]
    if mode == "frames":
        decision = bits[frame+8]
    else:
        decision = (decision+frame) % 2
    return (half != decision).astype(float)


def inject(record, s, mode, d, ppm, i):
    x, offset, elapsed, meta, geo = record
    n = offset.size
    if mode == "white":
        eps = np.random.default_rng([58844, i, s]).normal(size=offset.shape)
        sig = np.array([meta.sap_error, meta.pdc_error])[:, None, None]
        return np.where(np.isfinite(x), 1.+sig*eps, np.nan)
    rng = np.random.default_rng([68831, i, s])
    bits = rng.integers(2, size=n//36+16 if mode != "frames" else n//6+16)
    if mode == "periodic":
        bits = np.arange(len(bits)) % 2
    # In a local sector coordinate, slow clocks advance by fewer cycles.
    step = 1./(1.+ppm*1e-6)
    now = np.arange(n).reshape(offset.shape)
    delay = 0. if mode == "camera" else offset/2000.
    a = now+delay-origin(mode, i)/20+(now+delay+elapsed)*(step-1.)
    first = np.floor(a).astype(int)
    take = np.minimum(first+1-a, step)
    y = closed(first, bits, mode)*take
    y += closed(first+1, bits, mode)*np.minimum(1., step-take)
    if step > 1:
        y += closed(first+2, bits, mode)*np.maximum(0., step-take-1.)
    dim = np.array([meta.crowd, 1.])[:, None, None]*d
    return x*(1.-dim*y/step)


def analyze(data, mode, d=0., ppm=0, i=0):
    stages = []
    for s in SECTORS:
        x = data[s][0] if mode == "observed" else inject(data[s], s, mode, d, ppm, i)
        scores = data[s][-1].responses(x)
        stages.append(evaluate(scores, s, None if not stages else stages[0]["anchor"]))
    return stages, preference(stages)


def replay(data, mode, depth, ppm, i):
    stages, result = analyze(data, mode, depth, ppm, i)
    phi, cam = GRID*stages[0]["anchor"]
    truth = origin(mode, i)
    diff = abs((phi-truth+360) % 720-360)
    row = dict(mode=mode, depth=depth, ppm=ppm, trial=i, true_s=truth,
               estimate_s=phi, camera_s=cam, error_s=diff, **result)
    for s, r in zip(SECTORS, stages):
        row[f"peak{s}"] = GRID*r["peak"][0, 0]
        row[f"pass{s}"] = r["passed"][0].all()
        row[f"rank{s}"] = r["rank"][0].max()
    return row


def summary(df):
    rows = []
    for (mode, depth, ppm), a in df.groupby(["mode", "depth", "ppm"], sort=False):
        actual = a.loc[a.arrival, "error_s"]
        rows.append(dict(mode=mode, depth=depth, ppm=ppm, trials=len(a), detections=a.arrival.sum(),
                         camera=a.camera.sum(), distinct=a.distinct.sum(),
                         nearest=(actual <= 2.5).sum(), within10=(actual <= 10).sum(),
                         median_s=actual.median(), p90_s=actual.quantile(.9)))
    return pd.DataFrame(rows)


def calibrate(data, create=False):
    trials = []
    for mode, depth, ppm in settings():
        group = [replay(data, mode, depth, ppm, i) for i in range(36)]
        trials.extend(group)
        print(mode, depth, ppm, *(sum(row[k] for row in group)
                                  for k in ("arrival", "camera", "distinct")), flush=True)
    df = pd.DataFrame(trials)
    table("replays", df, create)
    table("sensitivity", summary(df), create)
    pin("calibration_lock.json", CALIBRATED, create)


def threshold(sensitivity, field):
    base = sensitivity[sensitivity["mode"] == "arrival"].sort_values("depth")
    hit = base.loc[base[field][::-1].cummin() >= 30, "depth"]
    return None if hit.empty else float(hit.min())


def observe(data, create=False):
    pin("calibration_lock.json", CALIBRATED)
    stages, result = analyze(data, "observed")
    rows, curves = [], []
    veto = {k: 0 for k in [*AUX, "coverage"]}
    with np.load(HERE/"control_profiles.npz") as packet:
        for s, stage in zip(SECTORS, stages):
            def log(stats, axis, k, label):
                p = stats["anchor"][axis]
                rows.append(dict(sector=s, clock=AXES[axis], channel=label,
                                 anchor_s=GRID*p, peak_s=GRID*stats["peak"][axis, k],
                                 raw=stats["agreement"][axis, k], centered=stats["observed"][axis, k],
                                 rank=stats["rank"][axis, k], chunks=stats["chunk"].shape[-1],
                                 passed=stats["passed"][axis, k]))
                curves.extend(dict(sector=s, clock=AXES[axis], channel=label,
                                    phase_s=GRID*q, score=value)
                              for q, value in enumerate(stats["curve"][axis, k]))
            for axis in (0, 1):
                for k, label in enumerate(["sap", "pdc"]):
                    log(stage, axis, k, label)
            for label in veto:
                raw = packet[f"{s}_{label}"][None, None]
                aux = evaluate(raw, s, stage["anchor"][:1])
                log(aux, 0, 0, label)
                veto[label] += int(aux["observed"][0, 0] > 0 and aux["rank"][0, 0] <= .01)
    observed = pd.DataFrame(rows)
    table("observed", observed, create)
    table("profiles", pd.DataFrame(curves), create)
    df = pd.read_csv(HERE/"sensitivity.csv")
    specific = bool((df.loc[df["mode"].isin(["frames", "white", "camera"]), "distinct"] <= 1).all())
    identified = threshold(df, "distinct")
    result.update(control_hits=veto, specific=specific, detection_depth=threshold(df, "detections"),
                  preference_depth=identified, candidate=bool(result["distinct"] and specific
                  and identified is not None and max(veto.values()) < 2))
    clean = {k: round(float(v), 11) if isinstance(v, np.floating) else v for k, v in result.items()}
    record("decision.json", clean, create)
    pin("results_lock.json", FINAL, create)
    print(observed[observed.channel.isin(["sap", "pdc"])].round(5).to_string(index=False))
    print(clean)


if __name__ == "__main__":
    if sys.argv[1:] == ["freeze"]:
        pin("plan.json", DESIGN, True)
    elif sys.argv[1:] == ["calibrate"]:
        calibrate(prepare(True), True)
    elif sys.argv[1:] == ["observe"]:
        records = prepare()
        controls(records, True)
        observe(records, True)
    else:
        sys.exit("Use freeze, calibrate or observe")

