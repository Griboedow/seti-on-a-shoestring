"""Use the frozen calibration and BER scoring with complete hindsight windows."""
import json
import math

import score
import tuning as t

COMMON = range(548, 573)


def observations(z):
    observed = {}
    for r in t.RATES:
        rows = []
        for p in t.POWERS:
            if (r, p) != ("1", -31):
                row = t.read(z, r, p, False)
            else:
                # The last two frequencies appear in the file but have no measurement.
                words = [line.split() for line in z.read(t.path(r, p, False)).splitlines()[2:]]
                assert [float(x) for x, _ in words] == [1e5*c for c in t.GRID]
                assert all(math.isnan(float(v)) for _, v in words[-2:])
                row = {int(float(x)/1e5): float(v) for x, v in words[:-2]}
                assert all(0 <= v <= 1 for v in row.values())
            rows.append(dict(first_tick=min(row), ber=list(row.values())))
        observed[r] = rows
    return observed


def complete_scores(calibration, observed):
    outcomes = {}
    for r in t.RATES:
        cal = calibration["data"][r]
        other = calibration["data"]["1" if r == "0.5" else "0.5"]
        rows = [{a["first_tick"]+i: value for i, value in enumerate(a["ber"])}
                for a in observed[r]]
        policies = {name: cal[name] for name in ("fixed", "adaptive", "amplitude", "weak_fixed")}
        policies.update(
            transfer_fixed=other["fixed"], transfer_adaptive=other["adaptive"],
            hindsight_fixed=t.choose(rows, COMMON, high=False),
            hindsight_adaptive=[t.choose([row], COMMON, high=False) for row in rows],
            hindsight_full=[t.choose([row], range(min(row)+1, max(row)), high=False) for row in rows])
        values = {name: score.evaluate(rows, carrier) for name, carrier in policies.items()}
        tests = {k: score.compare(values["adaptive"][k], values["fixed"][k])
                 for k in ("ber", "center", "worst")}
        tests["other_rate"] = score.compare(values["transfer_adaptive"]["ber"],
                                            values["transfer_fixed"]["ber"])
        outcomes[r] = dict(policies=values, comparisons=tests)
    outcomes["passed"] = all(outcomes[r]["comparisons"]["ber"][key]
                             for r in t.RATES for key in ("high_pass", "all_pass"))
    return outcomes


if __name__ == "__main__":
    for record in ("plan.json", "design.json", "forecast.json", "coverage_lock.json"):
        t.hashes(record)
    frozen = json.loads((t.HERE / "calibration.json").read_bytes())
    with t.archive() as src:
        data = observations(src)
    result = complete_scores(frozen, data)
    t.save_or_check("measurements.json", data)
    t.save_or_check("results.json", result)
    for rate in t.RATES:
        print(rate, "MBd", result[rate]["comparisons"]["ber"])
    print("Joint prediction:", result["passed"])
