"""Apply the frozen choices to Fig. 4 measurements and compute hindsight floors."""
import json
from statistics import mean

import tuning as t


def measured(archive):
    observed = {}
    for r in t.RATES:
        rows = [t.read(archive, r, p, False) for p in t.POWERS]
        observed[r] = [dict(first_tick=min(row), ber=list(row.values())) for row in rows]
    return observed


def evaluate(cells, choices):
    if isinstance(choices, int):
        choices = [choices]*len(cells)
    window = [[row[c-1], row[c], row[c+1]] for row, c in zip(cells, choices)]
    return dict(ticks=choices, ber=[mean(w) for w in window],
                center=[w[1] for w in window], worst=[max(w) for w in window])


def compare(a, f):
    high, fixed_high = mean(a[2:]), mean(f[2:])
    return dict(high_adaptive=high, high_fixed=fixed_high,
                mean_adaptive=mean(a), mean_fixed=mean(f),
                better=sum(i < j for i, j in zip(a, f)), equal=sum(i == j for i, j in zip(a, f)),
                worse=sum(i > j for i, j in zip(a, f)),
                high_pass=fixed_high > 0 and high <= .75*fixed_high,
                all_pass=mean(a) <= 1.1*mean(f))


def score(calibration, observed):
    results = {}
    for r in t.RATES:
        cal = calibration["data"][r]
        other = calibration["data"]["1" if r == "0.5" else "0.5"]
        rows = [{entry["first_tick"]+i: value for i, value in enumerate(entry["ber"])}
                for entry in observed[r]]
        policies = {name: cal[name] for name in ("fixed", "adaptive", "amplitude", "weak_fixed")}
        policies.update(
            transfer_fixed=other["fixed"], transfer_adaptive=other["adaptive"],
            hindsight_fixed=t.choose(rows, high=False),
            hindsight_adaptive=[t.choose([row], high=False) for row in rows],
            hindsight_full=[t.choose([row], range(min(row)+1, max(row)), high=False) for row in rows])
        values = {name: evaluate(rows, carrier) for name, carrier in policies.items()}
        tests = {k: compare(values["adaptive"][k], values["fixed"][k])
                 for k in ("ber", "center", "worst")}
        tests["other_rate"] = compare(values["transfer_adaptive"]["ber"],
                                      values["transfer_fixed"]["ber"])
        results[r] = dict(policies=values, comparisons=tests)
    results["passed"] = all(results[r]["comparisons"]["ber"][key]
                            for r in t.RATES for key in ("high_pass", "all_pass"))
    return results


if __name__ == "__main__":
    t.hashes("forecast.json")
    calibration = json.loads((t.HERE / "calibration.json").read_bytes())
    with t.archive() as src:
        data = measured(src)
    result = score(calibration, data)
    t.save_or_check("measurements.json", data)
    t.save_or_check("results.json", result)
    for rate in t.RATES:
        print(rate, "MBd", result[rate]["comparisons"]["ber"])
    print("Joint prediction:", result["passed"])
