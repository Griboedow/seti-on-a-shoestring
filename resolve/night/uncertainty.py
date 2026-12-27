"""Resample whole visits and common optical nights with a spectroscopic orbit."""
import numpy as np
import pandas as pd
from forecast import (ROOT, PROJECT, NIGHT, inputs, optical_windows, infrared_windows,
                      forecast, contrast)


def main():
    rng = np.random.default_rng(18170924)
    tables, _, centers, visit = inputs()
    windows = optical_windows(tables, centers)
    windows["W2"] = infrared_windows(tables["W2"], visit, centers[1]-centers[0])
    hold = {"ME2": NIGHT, "ME6": NIGHT, "W2": visit}
    optical = sorted((set(tables["ME2"].unit) | set(tables["ME6"].unit)) - {NIGHT})
    infrared = sorted(set(tables["W2"].unit) - {visit})
    rv = pd.read_csv(PROJECT / "epoch/rv.csv.gz").query("converged")
    # Phase coverage of 2010 WISE does not select spectroscopic orbits here.
    sample = rv.iloc[rng.integers(len(rv), size=1000)][["period", "epoch"]].to_numpy()
    print(len(rv), "converged orbits,", len(optical), "training nights,", len(infrared), "visits")
    predictions = []
    for period, epoch in sample:
        o, w = [rng.multinomial(len(ids), np.ones(len(ids))/len(ids))
                for ids in [optical, infrared]]
        record = {}
        for name, d in tables.items():
            a, b = windows[name][hold[name]][0]
            key, freq = (infrared, w) if name == "W2" else (optical, o)
            counts = np.r_[freq,0][pd.Index(key).get_indexer(d.unit)]
            for tag, multiplicity in [("orbit_only", None), ("resampled", counts)]:
                pred = forecast(d, (period, epoch), "orbit", [hold[name]], multiplicity)[1]
                record[tag, name] = contrast(pred, a, b)
            model = "field" if name == "W2" else "joint"
            pred = forecast(d, (period, epoch), model, [hold[name]], counts)[1]
            record["adjusted", name] = contrast(pred, a, b)
        for tag in ("orbit_only", "resampled", "adjusted"):
            record[tag, "paired"] = (record[tag, "ME2"] + record[tag, "ME6"]) / 2
        predictions.append(record)
    output = []
    for tag, name in predictions[0]:
        x = np.array([p[tag, name] for p in predictions])
        lo, med, hi = np.quantile(x, [.025,.50,.975])
        output.append(dict(source=tag, series=name, n=len(x), low=lo, median=med,
                           high=hi, declines=sum(x < 0)))
    result = pd.DataFrame(output)
    result.to_csv(ROOT / "uncertainty.csv", index=False, float_format="%.9f")
    print(result.to_string(index=False))


if __name__ == "__main__":
    main()
