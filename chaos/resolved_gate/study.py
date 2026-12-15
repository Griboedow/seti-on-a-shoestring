"""Calibrate with conditional replays before the observed whole-word scan."""
import sys

import numpy as np
import pandas as pd

from scan import SECTORS, DEPTHS, NULLS, profiles, test, result, replay
from source import (HERE, AUX, DESIGN, CALIBRATED, FINISHED, diagnostics, pin,
                    record, sectors, table)


def trial(data, mode, d, i):
    row = dict(mode=mode, depth=d, trial=i)
    accepted, precise = [], []
    expected = mode in ("alt", "flat", "paired", "periodic")
    for s in SECTORS:
        x, m = data[s]
        phase, z, acc = replay(x, m, mode, d, i, s)
        if s == SECTORS[0]:
            anchor = int(z["peak"][0])
            row.update(target=phase if expected else -1, anchor=anchor)
        for k, kind in enumerate(("sap", "pdc")):
            r = result(z, k, anchor, s == SECTORS[0])
            accepted.append(r["passed"])
            precise.append(acc[k])
            row[f"s{s}_{kind}"] = r["peak"]
            row[f"r{s}_{kind}"] = r["rank"]
            row[f"b{s}_{kind}"] = acc[k] if expected else np.nan
    row.update(acquired=expected and all(accepted[:2]) and anchor == phase,
               transfer=expected and all(accepted[2:]) and anchor == phase,
               blind=all(accepted), exact=expected and all(accepted) and anchor == phase,
               worst=min(precise) if expected else np.nan,
               accurate=expected and min(precise) >= .8)
    return row


def experiments():
    for mode in ("alt", "flat"):
        for d in DEPTHS:
            yield mode, d, 36
    for mode in NULLS+("periodic",):
        yield mode, 0. if mode == "noise" else .08, 36
    yield "paired", 1., 24


def calibrate(create=False):
    pin("plan.json", DESIGN)
    data = sectors()
    rows, summary = [], []
    for mode, depth, times in experiments():
        group = [trial(data, mode, depth, i) for i in range(times)]
        rows.extend(group)
        counts = {k: sum(int(r[k]) for r in group)
                  for k in ("acquired", "transfer", "blind", "exact", "accurate")}
        med = np.median([r["worst"] for r in group])
        summary.append(dict(mode=mode, depth=depth, trials=times, **counts, median_worst=med))
        print(mode, depth, counts["blind"], counts["exact"], med, flush=True)
    table("injections", pd.DataFrame(rows), create)
    table("sensitivity", pd.DataFrame(summary), create)
    pin("calibration_lock.json", CALIBRATED, create)


def threshold(sensitivity, field):
    grid = sensitivity[sensitivity["mode"] == "alt"].sort_values("depth")
    good = grid.loc[grid[field][::-1].cummin() >= 30, "depth"]
    return None if good.empty else float(good.min())


def observe(create=False):
    pin("plan.json", DESIGN)
    pin("calibration_lock.json", CALIBRATED)
    data = sectors()
    sensitivity = pd.read_csv(HERE/"sensitivity.csv")
    scan, coordinates = [], []
    veto = {k: 0 for k in [*AUX, "coverage"]}
    keep = []
    with np.load(HERE/"controls.npz") as packet:
        for s, (x, meta) in data.items():
            raw, count, _ = profiles(x)
            z = test(raw, count, s)
            if s <= 53:
                anchor = int(z["peak"][0])
            for kind in ("sap", "pdc", *veto):
                if kind in AUX:
                    signal, numbers = packet[f"{s}_{kind}"]
                    stats, j = test(signal[None], numbers, s), 0
                elif kind == "coverage":
                    stats, j = test(count[None].astype(float), count, s), 0
                else:
                    stats, j = z, int(kind == "pdc")
                r = result(stats, j, anchor, s <= 53)
                scan.append(dict(sector=s, channel=kind, anchor=anchor, **r))
                if s in SECTORS:
                    if kind in veto:
                        if stats is not None and r["peak"] == anchor and r["fixed"] <= .01:
                            veto[kind] += 1
                    else:
                        keep.append(r["passed"])
                if stats is not None:
                    for p in range(36):
                        coordinates.append(dict(sector=s, channel=kind, phase=p,
                            centered=stats["z"][j, p], raw=stats["raw"][j, p],
                            words=stats["complete"][p], fixed=stats["fixed"][j, p]))
    table("phases", pd.DataFrame(coordinates), create)
    measured = pd.DataFrame(scan)
    table("measured", measured, create)
    depth = threshold(sensitivity, "exact")
    specific = bool((sensitivity.loc[sensitivity["mode"].isin(NULLS), "blind"] <= 1).all())
    passes = all(keep) and depth is not None and specific and max(veto.values()) < 2
    decision = dict(phase=anchor, sectors_passed=all(keep), control_hits=veto, specific=specific,
                    exact_grid_depth=depth, bit_grid_depth=threshold(sensitivity, "accurate"),
                    candidate=passes)
    record("decision.json", decision, create)
    pin("results_lock.json", FINISHED, create)
    print(measured[measured.channel.isin(["sap", "pdc"])].round(5).to_string(index=False))
    print(decision)
    return measured


if __name__ == "__main__":
    if sys.argv[1:] == ["freeze"]:
        pin("plan.json", DESIGN, True)
    elif sys.argv[1:] == ["calibrate"]:
        diagnostics(True)
        calibrate(True)
    elif sys.argv[1:] == ["observe"]:
        observe(True)
    else:
        sys.exit("Use freeze, calibrate or observe")

