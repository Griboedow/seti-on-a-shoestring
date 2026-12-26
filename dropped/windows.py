"""Reproduce the phase-specific exposure count and conditional image recovery."""
import numpy as np
import pandas as pd

from acquire import ROOT
from pixels import read, closest, DT
from scan import artificial


def examine(forecast, host, files, events):
    period = host.koi_period
    target = forecast.phase
    f = files[(files.kepid == forecast.kepid) & (files.status == "ok") &
              (files.channel != forecast.channel)]
    e = events[(events.kepid == forecast.kepid) & (events.channel != forecast.channel) &
               (events.match == 1) & (events.test == "outside")]
    w = e[abs((e.phase-target+.5)%1-.5)*period <= 1.5*DT]
    opportunities, cycles, background = [], set(), []
    trials = []
    for info in f.itertuples():
        row, p = read(host, info)
        if p is None:
            continue
        out = p["outside"]
        u = (p["t"][out]-p["epoch"])/period-target
        select = abs(u-np.rint(u))*period <= 1.5*DT
        opportunities.append((info.quarter, info.channel, len(u), select.sum()))
        cycles.update(np.rint(u[select]).astype(int))
        pick = closest(out, p["t"], p["epoch"], period, target, .5*DT)
        idx = out[pick]
        temp = p["templates"][1-p["orbit"][idx] % 2]
        sample = artificial(row, p, "outside", target, idx, p["diff"][pick], temp)
        trials.extend(sample)
        background.append(sample[0]["trials"])
    result = dict(kepid=host.kepid, target=host.kepler_name, phase=target,
                  original_channel=forecast.channel, files=len(f), quarters=len(opportunities),
                  channels=len({a[1] for a in opportunities}), outside=sum(a[2] for a in opportunities),
                  window=sum(a[3] for a in opportunities), cycles=len(cycles), clean=sum(background),
                  any_phase=len(e), matches=len(w), distinct=w.orbit.nunique())
    for name in ("partial", "particle", "complete"):
        for level in (.005, .02, .10):
            label = str(round(level*1000)).zfill(3)
            result[f"{name}_{label}"] = sum(a["hits"] for a in trials
                                              if a["model"] == name and a["level"] == level)
    return result


if __name__ == "__main__":
    predictions = pd.read_csv(ROOT/"forecast.csv")
    files = pd.read_csv(ROOT/"late_files.csv")
    events = pd.read_csv(ROOT/"late_events.csv")
    hosts = pd.read_csv(ROOT/"hosts.csv").set_index("kepid", drop=False)
    results = [examine(r, hosts.loc[r.kepid], files, events)
               for r in predictions[predictions.test == "outside"].itertuples()]
    summary = pd.DataFrame(results)
    validation = pd.read_csv(ROOT/"validation.csv").query('test=="outside"')
    df = summary.merge(validation, on="kepid", validate="one_to_one")
    assert len(df) == len(summary)
    assert np.array_equal(df.distinct >= 2, df.image_repeat)
    df["ten_adjusted"] = (df["rank"]*10).clip(upper=1.)
    df.to_csv(ROOT/"windows.csv", index=False, float_format="%.13g")
    print(df.to_string(index=False))
