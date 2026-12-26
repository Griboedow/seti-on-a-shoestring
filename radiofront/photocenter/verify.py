"""Recount signs by reading the fixed-width separation field from the archive."""

import csv
from math import comb, hypot, isclose

from reduce import HERE, source


def tail(n, w):
    return sum(comb(n, k) for k in range(w, n + 1)) / 2**n


def run():
    path = source(
        23875628,
        "radio.dat",
        "35d47d600cc0fba57ddc5aa864ed7c3590e9c23c64c271d3881cc383ee78db38",
    )
    raw = path.read_text().splitlines()
    with (HERE / "pairs.csv").open() as f:
        rows = list(csv.DictReader(f))
    assert len({r["block"] for r in rows}) == len(rows) == 140
    assert len({r["star"] for r in rows}) == 70
    count, adj = 0, 0
    for l, h in zip(rows[::2], rows[1::2], strict=True):
        assert l["star"] == h["star"] and l["frequency"] == h["frequency"]
        assert l["star"] not in ("SRSC 00015", "SRSC 01282")
        assert float(l["obs"][:4]) > 2000 and l["obs"][:10] != h["obs"][:10]
        assert (
            h["limit"] == "0"
            and abs(float(h["high"])) - abs(float(l["high"])) >= 0.10 - 1e-8
        )
        values = []
        for row in (l, h):
            line = raw[int(row["row"]) - 1]
            assert line[:10] == row["star"]
            r = float(line[11:31])
            assert isclose(r, float(row["radius"]))
            assert isclose(float(line[354:362]), float(row["I"]))
            assert isclose(float(line[511:518]), float(row["V"]))
            scale = hypot(float(line[332:338]), float(line[339:345]), 0.5)
            values.append((r, r / scale))
        count += int(values[1][0] > values[0][0])
        adj += int(values[1][1] > values[0][1])
    assert (count, adj) == (38, 34)
    with (HERE / "quantized.csv").open() as f:
        rows = list(csv.DictReader(f))
    sets = {}
    for row in rows:
        line = raw[int(row["row"]) - 1]
        point = float(line[290:310]), float(line[311:331])
        sets.setdefault(row["star"], set()).add(point)
    assert len(sets) == 38 and all(len(s) == 1 for s in sets.values())
    print(
        "70 verified pairs and 38 fixed quartets. Exact tails",
        tail(70, count),
        tail(70, adj),
    )


if __name__ == "__main__":
    run()
