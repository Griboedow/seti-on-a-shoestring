"""Replay the three fixed weak forecasts outside the selection visits."""
from concurrent.futures import ProcessPoolExecutor
import numpy as np
import pandas as pd

from survey_paths import HERE, PANELS, lock, panel, visit, models, write, represent, Exposure
from signals import horizon, MIN_CHUNKS
from activity import weaker

FILES = ["epochs_plan.md", "epochs.py", "activity.py", "activity_lock.json", "C.csv", "trim.csv",
         "../return_epochs/selection.csv", "../return_epochs/plan.md"]
PERIODS = {38586438: 1.1112852952467152, 269762258: .33114, 308451526: .789353}


def subtract(v, period):
    phase = (v.t-.5)/(720*period) % 1
    bins = (128*phase).astype(int)
    centres = (np.arange(128)+.5)/128
    y = v.values.copy()
    for channel in y[:2]:
        shape = np.array([np.median(channel[bins == j]) if j in bins else np.nan for j in range(128)])
        ok = np.isfinite(shape)
        channel -= np.interp(phase, centres[ok], shape[ok], period=1.)-np.median(channel)
    return Exposure(v.cad, v.t, y, v.crowd)


def job(task):
    r, a = task
    PANELS["extra"] = "return_epochs"
    tic = r["TICID"]
    period = PERIODS[tic]
    mode = models()[str(tic)]["horizon"]["mode"]
    train = represent(visit(a), mode)[0]
    v = visit(dict(r, group="extra"))
    observations = []
    for case in ("full", "trim", "period", "shifted"):
        test = v
        if v is not None and case in ("period", "shifted"):
            test = subtract(v, period*(1 if case == "period" else 1.073))
        view = represent(test, mode)
        row = dict(TICID=tic, sector=r["sector"], period_days=period, mode=mode,
                   case=case, track="horizon", status="coverage", passed=False)
        if view is not None:
            y = view[0]
            if case == "trim":
                y = y[:, np.argsort(np.ptp(y[0], axis=1))[:-int(np.ceil(y.shape[1]/10))]]
            if y.shape[1] >= MIN_CHUNKS:
                s = horizon(train, y)
                row.update(status="usable", chunks=y.shape[1], **s,
                           passed=s["margin"] >= 0 and s["sky_gap"] < 0)
        observations.append(row)
    return observations


if __name__ == "__main__":
    lock("epochs", FILES)
    a = panel("A")
    src = pd.read_csv(HERE.parent/"return_epochs"/"manifest.csv")
    tasks = [(r, a[r["TICID"]]) for r in src.to_dict("records")]
    with ProcessPoolExecutor(max_workers=5) as pool:
        rows = [r for result in pool.map(job, tasks) for r in result]
    d = pd.DataFrame(rows)
    d["weak"] = weaker(d)
    write("epochs", d.to_dict("records"))
    print(d.groupby(["TICID", "case"]).agg(usable=("margin", "count"), strong=("passed", "sum"),
          weak=("weak", "sum"), median_q1=("pdc_q1", "median")).to_string())
