"""Precommit, select a duration on A, then release the remaining exposures."""
import sys

import numpy as np
import pandas as pd

from receiver import WIDTHS, ALT, energy, integrate, noise, starts, train, trial, valid
from source import GROUP, DESIGN, CHOICE, FINAL, pin, read, record, reduce, table


def select(create=False):
    pin("plan.json", DESIGN)
    blocks = list(read("A"))
    scores = []
    for w in WIDTHS:
        values = [energy(integrate(m[1], starts(m, w), w)[:, ALT]).mean() for _, m in blocks]
        scores.append(float(np.mean(values)))
    width = WIDTHS[1+int(np.argmax(scores[1:-1]))]
    result = {"tick_s": 10*width, "calibration": {str(10*w): round(y, 10)
                                                 for w, y in zip(WIDTHS, scores)}}
    record("selection.json", result, create)
    pin("choice_lock.json", CHOICE, create)
    return 10*width


def sweep(create=False):
    tick = select()
    fit = {w: train(list(read("A")), w) for w in WIDTHS}
    rows, checks, controls = [], [], {}
    for part in GROUP:
        for exp, m in read(part):
            draws = noise(exp, m)
            ok = valid(m)
            label = f"S{exp:03}"
            checks.append(dict(group=part, exposure=label, start=m[0, 0], stop=m[0, -1],
                               samples=len(ok), usable=ok.sum(), median_rate=np.median(m[1, ok])/10,
                               median_error=np.median(m[2, ok])/10, valid_sky=bool(draws[0]),
                               sky_levels=len(np.unique(m[3])), median_sky=np.median(m[3])/10))
            for w in WIDTHS:
                rec, drawscores = trial(m, w, fit[w], draws)
                rows.append(dict(group=part, exposure=label, tick_s=10*w, **rec))
                for kind, values in drawscores.items():
                    controls.setdefault((part, 10*w, kind), []).append(values)
    frame = pd.DataFrame(rows)
    table("checks", pd.DataFrame(checks), create)
    table("exposures", frame, create)
    assert (frame.zero == .5).all()
    out, passes = [], {}
    for (part, sec), sub in frame.groupby(["group", "tick_s"]):
        means = sub.drop(columns=["group", "exposure", "tick_s"]).mean().to_dict()
        for key in ["possible", "starts", "disjoint"]:
            means[key] = int(sub[key].sum())
        for label in ["count_read", "extra_error", "shuffle", "phase"]:
            v = np.mean(controls[part, sec, label], axis=0)
            means[label] = np.mean(v)
            means[label+"_05"], means[label+"_95"] = np.quantile(v, [.05, .95])
        out.append(dict(group=part, tick_s=sec, selected=sec == tick, **means))
    summary = pd.DataFrame(out)
    table("curve", summary, create)
    for part in ["B", "C"]:
        curve = summary[summary.group == part].set_index("tick_s")
        best = curve.loc[tick]
        diff = best.energy-curve.loc[[10, 120], "energy"].max()
        delta = best.energy-best.constant
        sufficient = (frame.starts > 0).all() and best.disjoint >= 8
        passes[part] = dict(coverage=bool(sufficient), endpoint_margin=round(float(diff), 9),
                            constant_margin=round(float(delta), 9), passed=bool(
                                sufficient and best.energy >= .70 and diff >= .05 and delta >= .10))
    result = dict(tick_s=tick, groups=passes, passed=all(v["passed"] for v in passes.values()))
    record("decision.json", result, create)
    pin("receipt.json", FINAL, create)
    print(summary[["group", "tick_s", "energy", "aligned", "constant", "gaussian",
                   "phase", "extra_error", "count_read"]].round(3).to_string(index=False))
    print(result)
    return summary


if __name__ == "__main__":
    if sys.argv[1:] == ["freeze"]:
        pin("plan.json", DESIGN, True)
    elif sys.argv[1:] == ["select"]:
        reduce("A", True)
        print("Selected", select(True), "seconds")
    elif sys.argv[1:] == ["confirm"]:
        select()
        for part in ("B", "C"):
            reduce(part, True)
        sweep(True)
    else:
        sys.exit("Use freeze, select or confirm.")

