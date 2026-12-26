"""Predict two target fluxes from eighteen positions on other detectors."""
import numpy as np
import pandas as pd

from contrast import ROOT, baseline, data, mad
from survey import load


STARS = [64836837, 331034236]


def series(entry):
    raw = data(entry, "fast")
    t, good, cad = raw["d"], raw["good"], raw["c"]
    i = np.flatnonzero(good)
    k = i[6:-6][cad[i[12:]]-cad[i[:-12]] == 12]
    a = t[:, [0, 3, 4]].copy()
    a[:, 0] /= np.median(a[good, 0])
    diff = baseline(a, k, 6)-a[k]
    columns = ["f", "x", "y"]
    return pd.DataFrame(diff, index=cad[k], columns=columns)


def rms(x):
    return np.sqrt(np.mean(x*x))


def check(k, flux, basis, trained, rejected):
    pair = rejected[rejected.tic == k]
    response = flux.reindex(basis.index)["f"].to_numpy()
    fit = trained & np.isfinite(response)
    test = ~trained & np.isfinite(response)
    x = np.column_stack([np.ones(len(basis)), basis])
    w = np.linalg.lstsq(x[fit], response[fit], rcond=None)[0]
    truth = response[test]
    estimate = x[test]@w
    cadence = basis.index.to_numpy()[test]
    hits = np.isin(cadence, pair.cadence)
    ranks = np.flatnonzero(~hits)
    largest = ranks[np.argsort(-abs(estimate[ranks]))[:12]]
    rows = pd.DataFrame(dict(tic=k, cadence=cadence, measured=truth, prediction=estimate,
                             selected=hits, top12=np.isin(np.arange(len(truth)), largest)))
    on = pair.merge(rows, on=["tic", "cadence"], how="left")
    valid = on.prediction.notna()
    np.testing.assert_allclose(on.measured[valid], (on.depth*on.sign)[valid], atol=1e-10)
    event = hits & (truth > 0) if k == STARS[0] else hits
    records = []
    for label, ix in [("optical", event), ("other", ~hits),
                      ("largest", rows.top12.to_numpy())]:
        if not ix.any():
            continue
        observed = rms(truth[ix]-estimate[ix])
        # Exact correlation for all cyclic shifts, including the origin.
        transform = np.fft.rfft
        corr = lambda u, v: np.fft.irfft(transform(u)*np.conj(transform(v)), n=len(u))
        errors = ((truth[ix]@truth[ix])-2*corr(truth*ix, estimate)+corr(ix, estimate**2))/ix.sum()
        np.testing.assert_allclose(errors[0], observed**2, atol=1e-14)
        records.append(dict(tic=k, subset=label, train=fit.sum(), test=test.sum(),
                            n=ix.sum(), correct=(truth[ix]*estimate[ix] > 0).sum(),
                            full=((truth[ix]*estimate[ix] > 0) &
                                  (abs(estimate[ix]) >= .5*abs(truth[ix]))).sum(),
                            rms=rms(truth[ix]), remaining=observed, gain=1-observed/rms(truth[ix]),
                            shift_rank=(errors <= errors[0]+1e-18).mean()))
    return records, rows.loc[hits | rows.top12], on


def main():
    d, _ = load()
    c = d["coverage"].query('sector==83 and camera==3 and group=="bright" and status=="ok"')
    entries = d["files"].merge(c[["tic", "sector", "ccd"]], on=["tic", "sector"], validate="one_to_one")
    assert set(entries[entries.ccd == 2].tic) == set(STARS)
    all_data = {e.tic: series(e) for e in entries.itertuples()}
    others = [v for k, v in all_data.items() if k not in STARS]
    assert len(others) == 9
    table = pd.concat([o[["x", "y"]] for o in others], axis=1).sort_index()
    sub = table[table.notna().sum(axis=1) >= 12]
    rejected = pd.read_csv(ROOT/"rejected.csv")
    rejected = rejected[rejected.tic.isin(STARS)]
    target = rejected[rejected.sign == 1]
    lo, hi = target.cadence.min()-2160, target.cadence.max()+2160
    trained = (sub.index < lo) | (sub.index > hi)
    scaled = sub.to_numpy()
    center = np.nanmedian(scaled[trained], axis=0)
    scale = 1.4826*np.nanmedian(abs(scaled[trained]-center), axis=0)
    x = np.nan_to_num((scaled-center)/scale)
    _, s, axes = np.linalg.svd(x[trained], full_matrices=False)
    print("Controls", len(others), "variance", np.sum(s[:2]**2)/np.sum(s**2))
    basis = pd.DataFrame(x@axes[:2].T, index=sub.index)
    summary, saved, selected = [], [], []
    for k in STARS:
        checks, rows, events = check(k, all_data[k], basis, trained, rejected)
        summary.extend(checks)
        saved.append(rows)
        selected.append(events)
    scores = pd.DataFrame(summary)
    for name, a in [("motion", scores), ("motion_trials", pd.concat(saved)),
                    ("motion_coverage", pd.concat(selected))]:
        a.to_csv(ROOT/(name+".csv"), index=False, float_format="%.11g")
    print(scores.to_string(index=False))
    print(pd.concat(saved).query("cadence in [10123685,10126981]").to_string(index=False))


if __name__ == "__main__":
    main()
