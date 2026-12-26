"""Upper and lower bounds on two ratios from unmixed and mixed sources."""
import argparse
from hashlib import sha256
from pathlib import Path
from urllib.request import urlopen

import numpy as np
import pandas as pd
from scipy.spatial import ConvexHull

from budget import catalog, read_vector
from retrieve import CACHE, SOURCE, retrieve


NAME = "StellarCompositionsSortFE.csv"
DIGEST = "057a8139ecc33f5ab60181e9e68981161f48d05bd8b4ccb3b5d976e97aa4a168"
NAMES = "Al Ti Ca Ni Fe Cr Si Na O C N".split()
PLANES = [("Si", "Ca", "Mg"), ("Cr", "Ti", "Fe")]


def references():
    file = CACHE/NAME
    data = file.read_bytes() if file.exists() else urlopen(SOURCE+NAME, timeout=40).read()
    assert sha256(data).hexdigest() == DIGEST
    if not file.exists():
        file.write_bytes(data)
    df = pd.read_csv(file, header=None, names=NAMES)
    assert (df.to_numpy() > 0).all()
    df["Mg"] = 1.
    return df


def hull(points):
    return points[ConvexHull(points).vertices]


def limits(points):
    # Traverse the counterclockwise hull from left to right along both sides.
    x = points[:, 0]
    left = np.flatnonzero(x == x.min())
    right = np.flatnonzero(x == x.max())
    parts = []
    for sign in [1, -1]:
        a = left[np.argmin(sign*points[left, 1])]
        b = right[np.argmin(sign*points[right, 1])]
        seq = (a+sign*np.arange(((b-a)*sign)%len(x)+1)) % len(x)
        assert np.all(np.diff(x[seq]) > 0)
        parts.append(np.log10(points[seq]))
    return parts


def polygons(refs, row, plane, horizon, n):
    raw = refs[list(plane)].to_numpy()
    vertices = hull(raw[:, :2]/raw[:, 2:])
    tau = read_vector(row, plane, "t_{}")
    assert np.all(tau > 0)
    t = np.linspace(0, float(row.t_Mg)*horizon, n+1)
    scale = np.exp(t[:, None]*(1/tau[2]-1/tau[:2]))
    inner = (vertices[None, :, :]*scale[:, None, :]).reshape(-1, 2)
    if not horizon:
        poly = limits(vertices)
        return poly, poly
    other = np.column_stack((scale[1:, 0], scale[:-1, 1]))
    reverse = np.column_stack((scale[:-1, 0], scale[1:, 1]))
    extra = (vertices[None, :, :]*np.vstack([other, reverse])[:, None, :]).reshape(-1, 2)
    return limits(hull(np.vstack([inner, extra]))), limits(hull(inner))


def score(x, y, bounds):
    # Coordinates are stored in log space. The edges are straight in linear space.
    lo, hi = bounds
    valid = (x >= lo[0, 0]) & (x <= lo[-1, 0])
    def edge(p):
        return np.log10(np.interp(10.**x, 10.**p[:, 0], 10.**p[:, 1]))
    low, high = edge(lo), edge(hi)
    return np.where(valid, (y > high).astype(int) - (y < low).astype(int), 2)


def eligible(row, plane):
    for elem in plane:
        name = f"log({elem}/H(e))"
        if not (float(row[name+"e"] or "0") > 0 and float(row["t_"+elem] or "0") > 0):
            return False
    return True


def classify(s):
    nominal = int(s[0])
    above, below, abstain = [np.mean(s[1:] == z) for z in [1, -1, 2]]
    direction = 1 if above >= below else -1
    fraction = max(above, below)
    return dict(nominal=nominal, high=above, low=below, abstain=abstain,
                direction=direction, fraction=fraction,
                passed=nominal == direction and fraction >= .95)


def measure(plane):
    refs = references()
    records = []
    for i, row in catalog().iterrows():
        if not eligible(row, plane):
            continue
        rng = np.random.default_rng([738860, i, PLANES.index(plane)])
        y = read_vector(row, plane, "log({}/H(e))")
        e = read_vector(row, plane, "log({}/H(e))e")
        vals = np.vstack([y, rng.normal(y, e, (32768, 3))])
        x, z = (vals[:, :2]-vals[:, 2:]).T
        for t, n in [(0, 64), (1, 64), (3, 64), (1, 256)]:
            outer, inner = polygons(refs, row, plane, t, n)
            a, b = score(x, z, outer), score(x, z, inner)
            assert np.all((b == 2) | (b == a) | (a == 0))
            records.append(dict(id=i, star=row.Star, horizon=t, segments=n,
                                log_x=x[0], log_y=z[0], changed=(a[1:] != b[1:]).sum(),
                                **classify(a)))
    return pd.DataFrame(records)


def main(transfer):
    retrieve()
    if transfer:
        selected = pd.read_csv("mineral_forecast.csv")
    df = measure(PLANES[int(transfer)])
    sample = df[(df.horizon == 1) & (df.segments == 64)].sort_values("fraction", ascending=False)
    if not transfer:
        selected = sample[sample.passed | (sample.fraction == sample.fraction.max())]
        selected[["id", "star", "direction", "passed"]].to_csv("mineral_forecast.csv", index=False)
    df.to_csv("titanium.csv" if transfer else "calcium.csv", index=False, float_format="%.11g")
    print(sample[["id", "star", "nominal", "high", "low", "abstain", "passed",
                  "changed"]].to_string(index=False))
    print("Selected", selected.id.tolist())


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--transfer", action="store_true")
    main(parser.parse_args().transfer)
