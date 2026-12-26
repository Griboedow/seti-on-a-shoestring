"""Recompute the exact frequency ratios without using the velocity shift code."""

import csv
from math import isclose

from reduce import HERE

C = 299792.458


def run():
    with (HERE / "lines.csv").open() as f:
        rows = {int(r["epoch"]): r for r in csv.DictReader(f)}
    with (HERE / "epochs.csv").open() as f:
        sample = list(csv.DictReader(f))
    second = third = triples = gas = available = total = 0
    best = float("inf")
    for visit in sample:
        e = int(visit["epoch"])
        row = rows[e]
        peaks = [
            list(map(float, row[name].split())) for name in ("SiO43", "SiO86", "SiO129")
        ]
        ok2 = ok3 = ok23 = same = False
        for v in peaks[0]:
            f1 = 43.122080 * (1 - v / C)
            dr = []
            for j, fj in ((2, 86.243442), (3, 129.363359)):
                errors = [abs(j * f1 - fj * (1 - u / C)) * C / fj for u in peaks[j - 1]]
                dr.append(min(errors))
            ok2 |= dr[0] <= 0.4
            ok3 |= dr[1] <= 0.4
            ok23 |= max(dr) <= 0.4
            same |= all(
                min(abs(v - u) for u in group) <= 0.4000001 for group in peaks[1:]
            )
            best = min(best, dr[1])
            available += all(
                float(row["low" + name]) - 0.4
                <= C * (1 - j * f1 / fj)
                <= float(row["high" + name]) + 0.4
                for j, fj, name in [(2, 86.243442, "86"), (3, 129.363359, "129")]
            )
            total += 1
        assert [str(q) for q in (ok2, ok3, ok23, same)] == [
            visit[k] for k in ("second", "third", "harmonic", "gas")
        ]
        second += ok2
        third += ok3
        triples += ok23
        gas += same
    assert (len(sample), second, third, triples, gas, total, available) == (
        32,
        13,
        0,
        0,
        15,
        106,
        20,
    )
    assert isclose(best, 0.87631158525, abs_tol=1.0e-7)
    print(
        "Verified all 32 epochs,",
        available,
        "of",
        total,
        "base peaks within both higher velocity extents.",
    )


if __name__ == "__main__":
    run()
