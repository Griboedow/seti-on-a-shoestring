"""Empirical errors and conditional injection sensitivity, weighting each unit equally."""
import numpy as np
import pandas as pd
from forecast import ROOT


def quantile(values, weights, p):
    order = np.argsort(values)
    index = np.searchsorted(np.cumsum(weights[order]), p*sum(weights))
    return values[order[index]]


def summarize(series, model, records):
    control = records[~records.selected]
    selected = records[records.selected].iloc[0]
    weight = 1 / control.groupby("unit").unit.transform("size").to_numpy()
    weight /= weight.sum()
    obs, pred, error = control[["observed", "predicted", "residual"]].to_numpy().T
    threshold = quantile(abs(error), weight, .95)
    return dict(series=series, model=model, units=control.unit.nunique(), pairs=len(control),
                measured=selected.observed, predicted=selected.predicted,
                residual=selected.residual, sign_accuracy=weight @ (pred*obs > 0),
                no_change_mae50=quantile(abs(obs), weight, .50),
                forecast_mae50=quantile(abs(error), weight, .50),
                abs_q95=threshold, as_large=weight @ (abs(error) >= abs(selected.residual)),
                **{f"power_{amount}": weight @ (error - amount < -threshold)
                   for amount in (0, 1, 3, 5)})


def main():
    data = pd.read_csv(ROOT / "forecasts.csv")
    paired = data[data.series != "W2"].groupby(["model","unit","selected"])
    paired = paired[["observed","predicted","residual"]].mean()[paired.size() == 2].reset_index()
    paired.to_csv(ROOT / "paired.csv", index=False, float_format="%.9f")
    output = [summarize(name, model, group)
              for (name, model), group in data.groupby(["series", "model"])]
    output += [summarize("paired", model, group) for model, group in paired.groupby("model")]
    summary = pd.DataFrame(output)
    print(summary.round(4).to_string(index=False))
    summary.to_csv(ROOT / "summary.csv", index=False, float_format="%.9f")
    for optical, infrared in [("orbit","orbit"), ("joint","field")]:
        error = summary.set_index(["series","model"])
        signs = np.sign([error.loc[s,m].residual for s,m in
                         [("ME2",optical),("ME6",optical),("W2",infrared)]])
        hits = [error.loc[s,m] for s,m in [("paired",optical),("W2",infrared)]]
        passed = len(set(signs)) == 1 and all(r.units >= 10 and abs(r.residual) > r.abs_q95
                                              for r in hits)
        print(optical, infrared, "joint excess:", passed)


if __name__ == "__main__":
    main()
