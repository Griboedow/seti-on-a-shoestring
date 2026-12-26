"""Enumerate exact velocity-strip vertices and candidate gain endpoints."""

import itertools
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
ASSIGNMENTS = {
    "fixed": (["B2"], ["R1"]),
    "either_red": (["B2"], ["R1", "R2"]),
    "any": (["B1", "B2", "B3", "B4"], ["R1", "R2"]),
}


def integer_data(data, blues, reds):
    rows = []
    for row in data[data.epoch > 25].itertuples():
        day = (row.date - data.date.iloc[0]).days
        for b, r in itertools.product(blues, reds):
            f = getattr(row, "flux_" + b)
            g = getattr(row, "flux_" + r)
            if np.isfinite(f) and np.isfinite(g):
                s = getattr(row, "v_" + b) + getattr(row, "v_" + r)
                rows.append(
                    [row.epoch, day, round(10 * f), round(10 * g), round(10 * s)]
                )
    return np.array(rows, dtype=np.int64).T


def exact(records, tol):
    epoch, day, blue, red, velocity = records
    # One bit per epoch. Many pair combinations on a date cannot add votes.
    bit = 1 << (epoch - 26)
    # Gain is 2r_i/(3b_i). Allowed ratios are [4r_i/(9b_i), r_i/b_i].
    cross = red[:, None] * blue
    gain_ok = (4 * cross <= 9 * cross.T) & (cross.T <= cross)
    flux_counts = np.bitwise_count(np.bitwise_or.reduce(gain_ok * bit, axis=1))
    i, j = np.where(day[:, None] < day)
    spans = np.tile(day[j] - day[i], 4)
    t0 = np.tile(day[i], 4)
    left = []
    right = []
    for a, b in itertools.product((-tol, tol), repeat=2):
        left.append(velocity[i] + a)
        right.append(velocity[j] + b)
    height = np.concatenate(left)
    rise = np.concatenate(right) - height
    offset = (height[:, None] - velocity) * spans[:, None] + rise[:, None] * (
        day - t0[:, None]
    )
    vmask = np.abs(offset) <= tol * spans[:, None]
    codes = vmask * bit
    vcounts = np.bitwise_count(np.bitwise_or.reduce(codes, axis=1))
    joint = 0
    winner = None
    for k in np.argsort(-flux_counts.astype(int)):
        if flux_counts[k] <= joint:
            break
        total = np.bitwise_or.reduce(codes[:, gain_ok[k]], axis=1)
        n = np.bitwise_count(total)
        index = n.argmax()
        if n[index] > joint:
            joint = int(n[index])
            winner = (k, index, int(total[index]))
    k, index, best = winner
    slope = rise[index] / spans[index]
    return {
        "dates": len(np.unique(epoch)),
        "pairs": len(epoch),
        "flux_max": flux_counts.max(),
        "velocity_max": vcounts.max(),
        "joint_max": joint,
        "gain_example": 2 * red[k] / (3 * blue[k]),
        "sum_at_start": (height[index] - slope * t0[index]) / 10,
        "sum_per_year": slope * 365.25 / 10,
        "matched_epochs": " ".join(str(x + 26) for x in range(25) if best & (1 << x)),
    }


def main():
    data = pd.read_csv(HERE / "water.csv", parse_dates=["date"])
    output = []
    for assignment, (blues, reds) in ASSIGNMENTS.items():
        records = integer_data(data, blues, reds)
        for tol in (4, 5):
            item = exact(records, tol)
            output.append({"assignment": assignment, "tolerance": tol / 10, **item})
    out = pd.DataFrame(output)
    print(out.to_string(index=False))
    out.to_csv(HERE / "coverage.csv", index=False, float_format="%.12g")


if __name__ == "__main__":
    main()
