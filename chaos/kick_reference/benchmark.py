"""Closed-form predictions for one unreferenced packet. No observational data."""
from math import ceil, erfc, fsum, pi, remainder, sqrt
from pathlib import Path
import csv
import hashlib
import json
import sys

HERE = Path(__file__).resolve().parent
DELTA = pi / 32
SIGMA = pi / 64
CASES = [("none", 0)] + [(kind, ratio) for kind in ("post", "pre", "substeps")
                         for ratio in (1, 4)]


def lock():
    for name, digest in json.loads((HERE / "plan.json").read_text()).items():
        b = (HERE / name).read_bytes().replace(b"\r\n", b"\n")
        if hashlib.sha256(b).hexdigest() != digest:
            raise ValueError(f"{name} changed after the protocol lock")


def q(x):
    return .5 * erfc(x / sqrt(2))


def wrapped_success(angle, sd):
    """Mass in all correct half-turns. Truncate beyond 12 standard deviations."""
    m = abs(remainder(angle, 2*pi))
    if m == 0 or m == pi:
        return .5
    k = ceil(12*sd/(2*pi)) + 1
    return fsum(q((2*pi*j - m)/sd) - q(((2*j+1)*pi - m)/sd)
                for j in range(-k, k+1))


def state_variance(g, kind, ratio):
    scale = {"none": 0, "pre": g*g, "post": 1,
             "substeps": {4: 5, 1: 2, -1: 2}.get(g)}[kind]
    return scale * (ratio * SIGMA)**2


def middle(g, v):
    sd = sqrt((6*g*g + 8*g + 6) * SIGMA**2 + 6*v)
    return wrapped_success(2*abs(g)*DELTA, sd)


def passive(v):
    a = 6*SIGMA**2 + 2*v
    b = 4*SIGMA**2 + v
    middle_upper = q(-DELTA * sqrt(2/(a+b)))
    edge_upper = q(-DELTA * sqrt(a / ((a-b)*(a+b))))
    # One edge changes one of the two second differences by ±delta.
    lost = q((pi-DELTA)/sqrt(a)) + q((pi+DELTA)/sqrt(a)) + 2*q(pi/sqrt(a))
    return middle_upper, max(.5, edge_upper-lost), edge_upper, lost


def predictions():
    for kind, ratio in CASES:
        v = state_variance(1, kind, ratio)
        center, lower, upper, lost = passive(v)
        gain = middle(4, state_variance(4, kind, ratio))
        conjugate = middle(-1, state_variance(-1, kind, ratio))
        yield dict(placement=kind, tau_over_sigma=ratio,
                   rotation_middle_sine=middle(1, v), rotation_middle_upper=center,
                   rotation_best_lower=lower, rotation_best_upper=upper,
                   wrap_penalty_bound=lost, doubling_twice=gain,
                   conjugation=conjugate, gain_over_rotation_upper=gain-upper)


def run(create=False):
    lock()
    rows = list(predictions())
    path = HERE / "benchmark.csv"
    if create and not path.exists():
        with path.open("x", encoding="utf-8", newline="") as out:
            writer = csv.DictWriter(out, fieldnames=list(rows[0]), lineterminator="\n")
            writer.writeheader()
            for row in rows:
                writer.writerow({k: f"{v:.15g}" if isinstance(v, float) else v for k, v in row.items()})
    with path.open(encoding="utf-8", newline="") as stream:
        saved = list(csv.DictReader(stream))
    assert len(saved) == len(rows)
    for old, row in zip(saved, rows):
        assert old.keys() == row.keys()
        assert old["placement"] == row["placement"]
        for key in list(row)[1:]:
            assert abs(float(old[key]) - row[key]) <= 1e-12 * max(abs(row[key]), 1e-300)
    assert rows[0]["gain_over_rotation_upper"] > .05
    assert rows[0]["conjugation"] > rows[0]["doubling_twice"]
    assert middle(16, 0) == .5
    print("Seven Gaussian comparisons and the G=16 middle-kick alias verified.")


if __name__ == "__main__":
    run("--create" in sys.argv)
