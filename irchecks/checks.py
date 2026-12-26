"""Offline NEOWISE transfer tests. See plan.md for predictions and thresholds."""
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
PRIMARY = ("candidate", "binary")
TESTS = ("exchange", "loop", "fade", "orbit")


def rms(a):
    return np.sqrt(np.mean(a**2, axis=-1))


def score(y, p):
    denominator = np.sum(y**2, axis=-1)
    with np.errstate(divide="ignore", invalid="ignore"):
        s = 1 - np.sum((y - p)**2, axis=-1) / denominator
    return np.where(denominator > 0, s, -np.inf)


def data():
    """Yield study, name, dates and pair of fluxes, normalized before injections."""
    visits = pd.concat([pd.read_csv(ROOT / "switching" / f"{half}_visits.csv")
                        for half in ("early", "late")])
    visits = visits[visits.field != "D05"]
    assert not visits.duplicated(["field", "slot", "mjd"]).any()
    for (field, slot), g in visits.groupby(["field", "slot"]):
        group = "field" if slot else ("candidate" if field.startswith("C") else "dust")
        name = f"{field}.{slot}" if slot else field
        d, x, y = g.sort_values("mjd")[["mjd", "f1", "f2"]].to_numpy().T
        early = d < 58474
        if early.sum() >= 8:
            yield group, name, d, x / np.median(x[early]), y / np.median(y[early])

    sample = pd.read_csv(ROOT / "magnetic/sample.csv")
    fits = pd.read_csv(ROOT / "magnetic/band_fits.csv")
    keep = (fits.run == "neo") & (fits.band == 2) & fits.usable & (fits.sat == 0)
    keep &= fits.name.isin(sample.name) & (fits.name != "LHS 1817")
    for name, g in fits[keep].groupby("name"):
        cols = ["mjd", "amp", "var_noise", "mean"]
        d, a, variance, y = g.sort_values("mjd")[cols].to_numpy().T
        early = d < 58474
        if early.sum() >= 8:
            scale = np.median(y[early])
            yield "binary", name, d, np.sqrt(np.maximum(a*a - variance, 0))/scale, y/scale


def center(z, direction):
    out = z.copy()
    for mask in (direction, ~direction):
        out[mask] -= out[mask].mean()
    return out


class Series:
    """One time half. Direction offsets are nuisance intercepts."""
    def __init__(self, t, direction, x, y):
        self.direction = direction
        self.x, self.y, self.t, self.cos, self.sin = (
            center(col, direction) for col in (x, y, t, np.cos(np.pi*t), np.sin(np.pi*t))
        )

    def fit(self, test):
        if test == "exchange":
            slope = np.linalg.lstsq(self.x[:, None], self.y, rcond=None)[0][0]
            return (slope,), slope < 0
        if test == "loop":
            design = np.column_stack((self.cos, self.sin))
            a, b = np.linalg.lstsq(design, self.x, rcond=None)[0]
            sign = 1 if self.y @ (a*self.sin - b*self.cos) >= 0 else -1
            return (a, b, sign), np.hypot(a, b) >= .04
        if test == "fade":
            slope = self.t @ ((self.x+self.y)/2) / (self.t @ self.t)
            return (slope,), slope <= -.01
        assert test == "orbit"
        return (.8,), True

    def evaluate(self, test, params, order=slice(None)):
        x, y = self.x, self.y
        if test == "exchange":
            return score(y[order], params[0]*x)
        if test == "orbit":
            return score(y, params[0]*x[order])
        if test == "loop":
            a, b, sign = params
            px, py = a*self.cos + b*self.sin, sign*(a*self.sin - b*self.cos)
        else:
            px = py = params[0]*self.t
        return np.minimum(score(x[order], px), score(y[order], py))

    def enough(self, test):
        return test in ("loop", "fade") or min(rms(self.x), rms(self.y)) >= .02

    def rank(self, test, params, observed):
        rng = np.random.default_rng(1817 + TESTS.index(test))
        order = np.tile(np.arange(len(self.t)), (19999, 1))
        for mask in (self.direction, ~self.direction):
            order[:, mask] = rng.permuted(order[:, mask], axis=1)
        sim = self.evaluate(test, params, order)
        return (1 + np.sum(sim >= observed - 1e-12)) / (1 + len(sim))


def inject(test, level, phase, sign, t):
    if test == "fade":
        return -level*t, -level*t
    if test == "loop":
        angle = np.pi*t + phase
        return level*np.cos(angle), sign*level*np.sin(angle)
    wave = level*np.cos(2*np.pi*t/2.7 + phase)
    if test == "orbit":
        return level + wave, .8*(level + wave)
    return wave, -wave


def run():
    rng = np.random.default_rng(1817)
    rows, simulations, nominees = [], [], {}
    for group, name, d, x, y in data():
        t = (d - d[0])/365.25
        direction = np.cos(2*np.pi*t) >= 0
        halves = [d < 58474, d >= 58494]
        if any(m.sum() < 8 or min(direction[m].sum(), (~direction[m]).sum()) < 3
               for m in halves):
            continue
        tests = TESTS[3:] if group == "binary" else TESTS[:3]
        phase, sign = rng.uniform(0, 2*np.pi), rng.choice([-1, 1])
        for test in tests:
            levels = [.015, .03] if test == "fade" else [.04, .10]
            if group not in ("field", "binary"):
                levels = []
            for level in [0, *levels]:
                dx, dy = inject(test, level, phase, sign, t)
                a, b = [Series(t[m], direction[m], (x+dx)[m], (y+dy)[m]) for m in halves]
                params, ok = a.fit(test)
                early = float(a.evaluate(test, params))
                late = float(b.evaluate(test, params))
                hit = ok and a.enough(test) and early >= .50
                both = hit and b.enough(test) and late >= .50
                info = dict(test=test, group=group, early_pass=int(hit), both=int(both))
                if level:
                    simulations.append(dict(**info, level=level))
                    continue
                rows.append(dict(**info, name=name, early_n=len(a.t), late_n=len(b.t),
                                 early=early, late=late, coefficient=params[0],
                                 sine=params[1] if test == "loop" else None,
                                 sign=params[2] if test == "loop" else None))
                if hit and group in PRIMARY:
                    key = (-early, name)
                    if test not in nominees or key < nominees[test][0]:
                        nominees[test] = key, b, params, rows[-1]

    for test, (_, b, params, row) in nominees.items():
        rank = b.rank(test, params, row["late"])
        row.update(rank=rank, adjusted=min(1., 4*rank))
    all_rows = pd.DataFrame(rows)
    detail = all_rows[all_rows.group != "field"]
    summary = all_rows.groupby(["test", "group"], as_index=False).agg(
        eligible=("name", "size"), early_pass=("early_pass", "sum"), both=("both", "sum"))
    recovery = pd.DataFrame(simulations).groupby(["test", "group", "level"], as_index=False).agg(
        trials=("both", "size"), early_pass=("early_pass", "sum"), both=("both", "sum"))
    for name, table in (("scores", detail), ("summary", summary), ("recovery", recovery)):
        table.to_csv(HERE / f"{name}.csv", index=False, float_format="%.9g")
        print(name, "\n", (table[table.early_pass == 1] if name == "scores" else table).to_string(index=False))


if __name__ == "__main__":
    run()
