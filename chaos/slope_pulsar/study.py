"""Fixed forecasts, attrition and time reversal compared with additive replays."""
import csv
import json
import numpy as np
from archive import HERE, pin, FS, WINDOW
import gate
from windows import STAGES, FROZEN, record, pulse, valid
from search import ORDERS, FFT, run, forecast
from replay import sensitivity, rms

OUTPUTS = ["forecast_lock.json", "study.py", "replay.py", "B_ranges.csv", "C_ranges.csv",
           "B.npz", "C.npz", "pulse.csv", "attrition.csv", "sky.csv", "sensitivity.csv"]


def check_forecasts(stats, ids):
    original = json.loads((HERE/"forecast.json").read_text())
    for method, r in stats.items():
        new = forecast(r, ids)
        old = original[method]
        for x, y in zip([new["diagnostic"]]+new["eligible"],
                        [old["diagnostic"]]+old["eligible"], strict=True):
            for key, value in x.items():
                np.testing.assert_allclose(value, y[key], atol=1e-10, rtol=1e-10)
    return original


def sky(data, stats, quality):
    ids = data["A"]["tested"]
    trained = check_forecasts(stats, ids)
    count, detail = [], []
    for method, r in stats.items():
        choices = trained[method]["eligible"]
        points = [("primary" if j == 0 else "other", row) for j, row in enumerate(choices)]
        points.append(("diagnostic", trained[method]["diagnostic"]))
        for j, stage in enumerate(STAGES):
            def through(x):
                return x[:, :j+1].all(axis=1)
            power = through(r["ratio"] >= 1.30)
            ab = through(r["projections"])
            ctrl = through(r["contrast"])
            ok = through(r["ok"])
            selected = ok & (ORDERS == r["pick"][:, None])
            count.append(dict(method=method, through=stage, positions=len(ids),
                              power=int(power[:, 0].sum()), both_projections=int(ab.sum()),
                              also_power=int((ab & power).sum()),
                              also_comparisons=int((ab & power & ctrl).sum()),
                              all_orders=int(ok.sum()), chosen_orders=int(selected.sum()),
                              pulse_good=int(quality)))
            for role, point in points:
                pos, order = point["position"], point["order"]
                idx, h = np.searchsorted(ids, pos), order-2
                assert ids[idx] == pos and ORDERS[h] == order
                feed, bin_id = divmod(pos, WINDOW)
                freq = np.fft.fftfreq(WINDOW, 1/FS)[bin_id]
                rate = (point["peak"]/FFT+.5) % 1-.5
                values = {k:float(r[k][idx, j, h]) for k in ("ratio", "a", "b", "off_a", "off_b",
                                                           "blank_a", "blank_b", "width", "raw")}
                detail.append(dict(method=method, role=role, block=stage, feed="XY"[feed],
                                   bin=bin_id, baseband_hz=freq, order=order,
                                   powered_turns_per_spin=rate, phi=point["phi"], **values,
                                   passed=int(r["ok"][idx, j, h])))
    return count, detail


def calculate(raw=False):
    gate.check(raw)
    pin("forecast_lock.json", FROZEN)
    data = {s:record(s, raw=raw) for s in STAGES}
    quality = pulse(data)
    stats = run(data)
    ok = gate.check()["pulse"] and all(row["good"] for row in quality)
    count, detail = sky(data, stats, ok)
    return {"pulse.csv":quality, "attrition.csv":count, "sky.csv":detail,
            "sensitivity.csv":sensitivity(data, stats)}


if __name__ == "__main__":
    for key, values in calculate().items():
        with (HERE/key).open("w", newline="") as fp:
            writer = csv.DictWriter(fp, fieldnames=list(values[0]), lineterminator="\n")
            writer.writeheader()
            writer.writerows(values)
    pin("results.json", OUTPUTS, True)
