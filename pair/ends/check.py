"""Offline cross-checks using saved event estimates and shifted controls."""
import csv
from pathlib import Path
from statistics import mean

HERE = Path(__file__).resolve().parent


def read(name):
    with (HERE / f"{name}.csv").open() as f:
        return list(csv.DictReader(f))


def close(a, b):
    assert abs(float(a) - float(b)) < 1e-8, (a, b)


summary, events, shifts = (read(name) for name in ("summary","events","shifts"))
assert len(summary) == 10
for row in summary:
    def keep(x):
        return x["name"] == row["name"] and x["campaign"] == row["campaign"]

    if row["shifts"] == "0":
        assert int(row["n"]) < 5
        continue
    e = [r for r in events if keep(r) and r["usable"] == "True"]
    ref = [r for r in shifts if keep(r)]
    assert len(e) == int(row["n"]) and len(ref) == 1+int(row["shifts"])
    close(row["paired"], mean(min(float(r["lower"]),float(r["upper"]))>0 for r in e))
    for k in ("lower","upper"):
        vals = [float(r[k]) for r in e]
        close(row[k], mean(vals))
        close(row["omit3_"+k], mean(sorted(vals)[:-3]))
        for i,r in enumerate(e):
            close(r["omit_"+k], mean(vals[:i]+vals[i+1:]))
    for k, label in [("lower","rank_lower"), ("upper","rank_upper"), ("paired","rank_pair")]:
        close(row[label], mean(float(r[k])>=float(row[k]) for r in ref))
    for k in ("split","lower_only","upper_only"):
        close(row[k], sum(int(r[k]) for r in ref if r["shift"]!="0"))
e = [r for r in events if r["name"] == "HD 139139"]
for pref in ("","raw_"):
    assert [int(r["event"]) for r in e if min(float(r[pref+"lower"]),float(r[pref+"upper"]))<=0] == [8,16]
print("Verified omission means, ranks, sign counts and replay totals.")
