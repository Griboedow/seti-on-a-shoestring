"""Use the remaining scans of each visit to predict a deleted pair."""
import numpy as np
import pandas as pd

from forecast import (ROOT, PROJECT, NIGHT, inputs, center, optical_windows,
                      infrared_windows, contrast)
from evaluate import quantile


def design(t, period, epoch, peak):
    phi = 2*np.pi*((t-epoch)/period-peak)
    return np.stack((np.ones_like(phi), np.cos(phi), np.sin(phi),
                     np.cos(2*phi), np.sin(2*phi)), axis=-1)


def local(d, unit, a, b, x, field=False):
    same = d.block.values == d.block.iloc[a[0]]
    assert same[np.r_[a,b]].all() and (d.unit[same] == unit).all()
    same[np.r_[a,b]] = False
    scale = np.sqrt(d.weight.values[same])/100
    A = x[same]*scale[:,None]
    count = len(np.unique(d.bjd.values[same]))
    record = dict(unit=unit, first=d.bjd.iloc[a[0]], second=d.bjd.iloc[b[0]], n=count,
                  condition=np.linalg.cond(A) if count else np.nan, eligible=False)
    if count < 7 or record["condition"] > 10 or np.linalg.matrix_rank(A) < 5:
        return record
    w = np.sqrt(d.weight.values) / 100
    obs = d.obs.values
    if field:
        obs = obs - 100*np.log(d["all"].values)
    cov = np.linalg.inv(A.T @ A)
    beta = np.linalg.lstsq(A, obs[same]*scale, rcond=None)[0]
    prediction = contrast(x @ beta, a, b)
    actual = contrast(obs, a, b)
    record.update(eligible=True, c1=beta[1], c1_se=np.sqrt(cov[1,1]), observed=actual,
                  predicted=prediction, residual=actual-prediction)
    if len(a) == len(b) == 1:  # formal errors only for the two individual W2 scans
        delta = x[b[0]]-x[a[0]]
        v = delta @ cov @ delta
        record.update(prediction_se=np.sqrt(v),
                      total_se=np.sqrt(v + 1/w[a[0]]**2 + 1/w[b[0]]**2))
    return record


def clock_check(d, mask, pair):
    clocks = pd.read_csv(PROJECT / "epoch/rv.csv.gz").query("converged")
    X = design(d.bjd.values, *[clocks[k].to_numpy()[:,None]
                               for k in ("period","epoch","combined_W2")])
    root = np.sqrt(d.weight.values[mask])/100
    A = X[:,mask]*root[None,:,None]
    assert np.max(np.linalg.cond(A)) <= 10
    inverse = np.linalg.pinv(A)
    out = []
    for field in [False, True]:
        y = d.obs.values.copy()
        if field:
            y -= 100*np.log(d["all"].values)
        coef = inverse @ (root*y[mask])
        pred = np.sum((X[:, pair[1]]-X[:, pair[0]])*coef, axis=1)
        for label, series in [("c1",coef[:,1]), ("contrast",pred)]:
            lo, med, hi = np.quantile(series, [.025,.5,.975])
            out.append(dict(field=field, term=label, n=len(series), negative=sum(series<0),
                            low=lo, median=med, high=hi))
    return pd.DataFrame(out)


def simulate(d, visit, x, mask, pair):
    other = d.unit.values != visit
    weights = d.weight.values
    z = center(np.column_stack((x[other,1:], d.obs.values[other])),
               weights[other], d.unit.values[other])*np.sqrt(weights[other,None])
    beta = np.linalg.lstsq(z[:,:-1],z[:,-1],rcond=None)[0]
    root = np.sqrt(weights[mask])/100
    A = x[mask]*root[:,None]
    inverse = np.linalg.pinv(A)
    delta = x[pair[1]]-x[pair[0]]
    sigma_c1 = np.linalg.norm(inverse[1])
    sigma_diff = np.linalg.norm(delta @ inverse)
    draws = np.random.default_rng(63980).standard_normal((10000,len(root)))
    rows = []
    for c1 in [.6, -.6]:
        truth = np.r_[0, c1, beta[1:]]
        sample = (draws + A @ truth) @ inverse.T
        diff = sample @ delta
        flag = (sample[:,1]<-2*sigma_c1) & (diff < -2*sigma_diff)
        rows.append(dict(original_c1=beta[0], original_diff=delta[1:] @ beta,
                         imposed_c1=c1, expected_diff=delta @ truth, draws=len(draws),
                         negative_c1=sum(sample[:,1] < 0), both_cuts=sum(flag)))
    return pd.DataFrame(rows)


def main():
    tables, clock, centers, visit = inputs()
    peak = pd.read_csv(PROJECT / "epoch/fits.csv").query(
        "mode=='joint' and band=='rv' and not elliptic").combined_W2.item()
    windows = optical_windows(tables, centers)
    d = tables["W2"]
    windows["W2"] = infrared_windows(d, visit, centers[1]-centers[0])
    rows = []
    for name, g in tables.items():
        x = design(g.bjd.values, *clock, peak)
        for unit, cases in windows[name].items():
            if name != "W2" and unit != NIGHT:
                continue
            for a,b in cases:
                for field in [False, True] if name == "W2" else [False]:
                    r = local(g, unit, a, b, x, field)
                    rows.append(dict(series=name, field=field, selected=unit in (NIGHT,visit), **r))
    fits = pd.DataFrame(rows)
    print(fits[fits.selected].to_string(index=False))
    cal = []
    for field, frame in fits[~fits.selected].groupby("field"):
        g = frame[frame.eligible]
        wt = (1/g.groupby("unit").unit.transform("size")).to_numpy()
        wt = wt / wt.sum()
        relative = abs(g.residual.values/g.total_se.values)
        selected = fits[(fits.series == "W2") & fits.selected & (fits.field == field)].iloc[0]
        as_large = wt @ (abs(g.residual.values) >= abs(selected.residual))
        cal.append(dict(field=field, pairs=len(frame), eligible=len(g), visits=g.unit.nunique(),
                        sign=wt @ ((g.predicted*g.observed).values > 0), as_large=as_large,
                        median_abs=quantile(abs(g.residual.values),wt,.5),
                        q95_abs=quantile(abs(g.residual.values),wt,.95),
                        within_1se=wt @ (relative<=1), within_2se=wt @ (relative<=2)))
    pair = [a.item() for a in windows["W2"][visit][0]]
    keep = (d.unit.values == visit)
    keep[pair] = False
    assert sum(keep) == 9
    # Post-fit accounting of the linear effect of dividing each scan by its
    # field median. A control correction can strongly affect an extrapolation.
    X = design(d.bjd.values,*clock,peak)
    weights = np.sqrt(d.weight.values[keep]) / 100
    delta = X[pair[1]] - X[pair[0]]
    leverage = (delta @ np.linalg.pinv(X[keep]*weights[:,None])) * weights
    impact = d.loc[keep, ["scan_id","mjd","phase","all","n_all"]].copy()
    impact["prediction_weight"] = leverage
    impact["correction"] = -100*np.log(impact["all"])
    impact["contribution"] = impact.correction * leverage
    assert abs(leverage.sum()) < 1e-8
    for name, records in [("local",fits), ("impact", impact), ("local_controls",pd.DataFrame(cal)),
                          ("local_clocks",clock_check(d,keep,pair)),
                          ("reversals",simulate(d,visit,design(d.bjd.values,*clock,peak),keep,pair))]:
        if name != "local":
            print(records.to_string(index=False))
        records.to_csv(ROOT / (name+".csv"), index=False, float_format="%.10f")


if __name__ == "__main__":
    main()
