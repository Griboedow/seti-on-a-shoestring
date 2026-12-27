"""Descriptive post-fit check of every training night's leverage. No exclusions in the test."""
from forecast import ROOT, NIGHT, inputs, forecast, contrast, infrared_windows, optical_windows
import numpy as np
import pandas as pd

tables, clock, centers, visit = inputs()
windows = optical_windows(tables, centers)
windows["W2"] = infrared_windows(tables["W2"], visit, centers[1]-centers[0])
rows = []
for name, data in tables.items():
    hold = NIGHT if name != "W2" else visit
    i, j = windows[name][hold][0]
    for model in ["orbit", "joint" if name != "W2" else "field"]:
        _, y = forecast(data, clock, model, [hold])
        original = contrast(y, i, j)
        for omit in sorted(set(data.unit) - {hold}):
            _, y = forecast(data, clock, model, [hold, omit])
            changed = contrast(y, i, j)
            rows.append(dict(series=name, model=model, omit=omit,
                             forecast=changed, shift=changed-original))
df = pd.DataFrame(rows)
df.to_csv(ROOT / "influence.csv", index=False, float_format="%.9f")
for key, d in df.groupby(["series","model"]):
    peak = d.loc[d["shift"].abs().idxmax()]
    print(*key, "range", d.forecast.min(), d.forecast.max(), "largest change", peak.to_dict())
