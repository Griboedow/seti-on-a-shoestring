"""A vertical contrast that does not veto uncertain horizontal measurements."""
import argparse
import csv

import numpy as np
import pandas as pd

from budget import CACHE, catalog, read_vector
from minerals import PLANES, eligible, polygons, references
from retrieve import retrieve

TRANSFER = [223, 229]
CUT = 1.644854


def new_stars():
    rows = list(csv.reader(open(CACHE / "WDInputData.csv")))
    df = pd.DataFrame([r for r in rows[1:] if len(r) == len(rows[0])], columns=rows[0])
    df.ID = df.ID.astype(int)
    return df.set_index("ID").loc[TRANSFER]


def extreme(bounds):
    values = []
    for side in bounds:
        x, y = 10.**side.T
        m = np.diff(y)/np.diff(x)
        b = y[:-1]-m*x[:-1]
        stationary = np.divide(b, m, out=np.zeros_like(b), where=m != 0)
        use = (x[:-1] < stationary) & (stationary < x[1:])
        t = stationary[use]
        values.extend(np.log10(y/np.sqrt(x)))
        values.extend(np.log10((m[use]*t+b[use])/np.sqrt(t)))
    return min(values), max(values)


def measure(q, row, refs, plane, t, mixtures):
    err = read_vector(row, plane, "log({}/H(e))e")
    sigma = np.sqrt((err[0]**2+err[2]**2)/4+err[1]**2)
    outer, _ = polygons(refs, row, plane, t, 64)
    lo, hi = extreme(outer)
    contrast = np.array([-.5, 1., -.5])
    z = read_vector(row, plane, "log({}/H(e))")@contrast
    zmin, zmax = (z-lo)/sigma, (z-hi)/sigma
    result = dict(id=q, star=row.Star, horizon=t, element=plane[1], contrast=z,
                  sigma=sigma, low=lo, high=hi, zlow=zmin, zhigh=zmax,
                  side=int(zmax >= CUT)-int(zmin <= -CUT))
    if t != 1:
        return result, None
    ids, age, mass, rng = mixtures
    ratios = refs[list(plane)].to_numpy()[ids]
    tau = read_vector(row, plane, "t_{}")
    observed = (mass[:, :, None]*ratios*np.exp(-age[:, :, None]/tau)).sum(axis=1)
    true = np.log10(observed)@contrast
    assert np.all((true <= hi) & (true >= lo))
    clones = true + rng.normal(0., err, size=observed.shape)@contrast
    outcomes = {}
    for shift in [-1., -.6, -.3, 0., .3, .6, 1.]:
        outcomes[shift] = ((clones+shift-hi >= CUT*sigma).astype(int) -
                           (clones+shift-lo <= -CUT*sigma).astype(int))
    return result, outcomes


def run(stage):
    retrieve()
    refs = references()
    stars = new_stars() if stage == "transfer" else catalog()
    measurements, trials = [], []
    for i, row in stars.iterrows():
        if not all(eligible(row, plane) for plane in PLANES):
            continue
        rng = np.random.default_rng([319318, i])
        shape = (512, 3)
        mixtures = (rng.integers(len(refs), size=shape), rng.random(shape)*float(row.t_Mg),
                    rng.exponential(size=shape), rng)
        for t in (0, 1, 3):
            both = []
            for plane in PLANES:
                r, decisions = measure(i, row, refs, plane, t, mixtures)
                measurements.append(r)
                both.append(decisions)
            if t != 1:
                continue
            for shift in both[0]:
                a, b = [v[shift] for v in both]
                trials.append(dict(id=i, star=row.Star, shift=shift, trials=len(a),
                                   above=((a == 1) & (b == 1)).sum(),
                                   below=((a == -1) & (b == -1)).sum(),
                                   opposite=(a*b < 0).sum()))
    result = pd.DataFrame(measurements)
    result.to_csv(f"{stage}_contrast.csv", index=False, float_format="%.12g")
    cal = pd.DataFrame(trials)
    cal.to_csv(f"{stage}_rates.csv", index=False)
    print(result[(result.side != 0) | ((result.horizon == 1) & result.id.isin(TRANSFER))].to_string(index=False))
    print(cal.groupby("shift")[["trials", "above", "below", "opposite"]].sum())


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--transfer", action="store_true")
    run("transfer" if parser.parse_args().transfer else "original")
