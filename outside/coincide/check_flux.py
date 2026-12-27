"""Offline cross-check using direct pair enumeration and log-flux ratios."""
import csv
from itertools import combinations
from math import hypot, isclose
from pathlib import Path
from statistics import median

ROOT = Path(__file__).resolve().parent


def read(name):
    with open(ROOT / name) as f:
        return list(csv.DictReader(f))


ir = {r["scan_id"]: (float(r["mjd"]), float(r["y"]), float(r["w"]))
      for r in read("../../floor/target.csv") if r["run"] == "neo"}
selected = ["63976a", "63980a"]
(a, first, wa), (b, second, wb) = [ir[k] for k in selected]
delta = second-first
error = hypot(wa**-.5, wb**-.5)
print("W2 formal difference/error", delta/error)
all_pairs = {}
for x, y in combinations(sorted(ir, key=lambda k: ir[k][0]), 2):
    if int(ir[x][0]) == int(a) or int(ir[y][0]) == int(a):
        continue
    if abs((ir[y][0]-ir[x][0]) - (b-a)) * 1440 <= 15:
        all_pairs[(x, y)] = ir[y][1]-ir[x][1]
saved = {(r["first"], r["second"]): float(r["delta_mjy"]) for r in read("lags.csv")}
assert all_pairs.keys() == saved.keys()
assert all(isclose(v, saved[k], abs_tol=1e-8) for k, v in all_pairs.items())
print(sum(abs(v) < abs(delta) for v in all_pairs.values()), "of", len(saved), "changes smaller")

d = read("optical.csv")
matches = [r for r in read("pairs.csv") if r["series"] == "MEarth" and abs(float(r["dt_s"])) <= 900]
assert len(d) == len(matches) == 20
for r in d:
    assert float(r["flags"]) == float(r["trigger"]) == 0
    assert 0 < float(r["err"]) < .1 and abs(float(r["mag"])) < 1 and abs(float(r["corrected"])) < 1
    assert sum(x["label"] == r["tel"] and x["scan_id"] == r["scan"] and
               abs(float(x["opt_bjd"]) - float(r["bjd"])) < 1e-8 for x in matches) == 1
for row in read("changes.csv"):
    levels = []
    for scan in selected:
        points = [r for r in d if r["tel"] == row["tel"] and r["scan"] == scan]
        if row["statistic"] == "nearest":
            points = [min(points, key=lambda x: abs(float(x["offset_s"])))]
        levels.append(median(-float(x[row["column"]])/2.5 for x in points))
    ratio = 10**levels[1]/10**levels[0]
    assert isclose(100*(ratio-1), float(row["flux_change_pct"]), abs_tol=1e-8)
    assert ((ratio-1)*delta > 0) == (row["same_sign"] == "True")
print("Checked all optical points and contrasts")
for tel in ["2", "6"]:
    stable = {(r["segment"], r["version"], abs(float(r["angle"])) > 90)
              for r in d if r["tel"] == tel}
    assert len(stable) == 1
assert len([r for r in d if float(r["zero"]) < -.5]) == 2
assert all(r["scan"] == selected[1] and r["tel"] == "6" for r in d if float(r["zero"]) < -.5)
print("Stable configurations, two later telescope 6 zero-point cautions")
