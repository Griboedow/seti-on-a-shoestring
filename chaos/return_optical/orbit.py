"""Test the published eclipse timing period without a period search."""
import numpy as np
import pandas as pd

from survey_paths import HERE, PANELS, lock, panel, visit, models, write, represent, Exposure
from signals import horizon
from epochs import PERIODS, subtract
from activity import weaker

FILES = ["orbit_plan.md", "orbit.py", "epochs_lock.json", "epochs.csv"]
TIC = 269762258
ORBIT = 1.324600


def alternate(v, period):
    turns = (v.t-.5)/(720*period)
    parity = np.floor(turns).astype(int) % 2
    phase = turns % 1
    bins = (128*phase).astype(int)
    centres = (np.arange(128)+.5)/128
    y = v.values.copy()
    for channel, original in zip(y[:2], v.values[:2]):
        for test in (0, 1):
            sel = parity == test
            shape = np.array([np.median(original[(~sel) & (bins == j)]) if j in bins[~sel]
                              else np.nan for j in range(128)])
            ok = np.isfinite(shape)
            assert ok.sum() >= 96
            channel[sel] -= np.interp(phase[sel], centres[ok], shape[ok], period=1.)-np.median(original[~sel])
    return Exposure(v.cad, v.t, y, v.crowd)


def run():
    lock("orbit", FILES, True)
    rows = [panel(s)[TIC] for s in "ABC"]
    PANELS["extra"] = "return_epochs"
    d = pd.read_csv(HERE.parent/"return_epochs"/"manifest.csv")
    rows.extend(dict(r, group="extra", stage="additional") for r in d[d.TICID.eq(TIC)].to_dict("records"))
    mode = models()[str(TIC)]["horizon"]["mode"]
    train = represent(visit(rows[0]), mode)[0]
    scores = []
    for r in rows:
        v = visit(r)
        for label, p in [("catalogue", PERIODS[TIC]), ("orbit", ORBIT), ("shift", 1.073*ORBIT)]:
            for fn in (subtract, alternate):
                x = fn(v, p)
                y = represent(x, mode)[0]
                s = horizon(train, y)
                r2 = 1-x.values[0].var()/v.values[0].var()
                scores.append(dict(sector=r["sector"], stage=r["stage"], track="horizon", status="usable",
                                   model=label, period=p, procedure=fn.__name__, r2=r2, **s))
    out = pd.DataFrame(scores)
    out["weak"] = weaker(out)
    write("orbit", out.to_dict("records"))
    print(out.groupby(["procedure", "model"]).agg(weak=("weak", "sum"), median_q1=("pdc_q1", "median"),
          median_r2=("r2", "median")))
    print(out[out.model.eq("orbit")][["sector", "procedure", "pdc_q1", "pdc_linear", "weak"]].round(4))


if __name__ == "__main__":
    run()
