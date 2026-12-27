"""Recount archived infrared and orbit diagnostics using stored reductions."""
import csv
from collections import defaultdict
from math import hypot
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def rows(name, **filters):
    with (ROOT / f"{name}.csv").open(encoding="utf-8-sig", newline="") as stream:
        return [r for r in csv.DictReader(stream)
                if all(r[k] == str(v) for k, v in filters.items())]


def check(label, actual, expected):
    if actual != expected:
        raise ValueError(f"{label} gave {actual}, expected {expected}")
    print(label, actual)


def infrared():
    local = rows("infrared/local_screen", selected=True)
    motion = rows("infrared/motion_screen", selected=True)
    simp = min((r for r in local if r["w3_test"] == "True"), key=lambda r: float(r["k_wise"]))
    ratio = 10 ** (.4 * (float(simp["J_pred"]) - float(simp["JM"])))
    check("Closest WISE match, W3 residual (mag), J flux ratio",
          (simp["name"], round(float(simp["W3"]) - float(simp["W3_pred"]), 4), round(ratio)),
          ("SIMP J013656.57+093347.3", .0047, 128))
    for sample, expected in ((local, (246, 45, 0)), (motion, (120, 28, 0))):
        both = [r for r in sample if r["w3_test"] == r["j_test"] == "True"]
        check("Selected, both W3 and J, compatible",
              (len(sample), len(both), sum(float(r["k_all"]) <= 3 for r in both)), expected)
    passes = [r["name"] for r in motion if int(r["n_bands"]) >= 3 and float(r["k_all"]) <= 3]
    check("Motion matches with any extra band", passes, ["J052126.30+102528.3"])
    missing = rows("infrared/forced_w3", J_available=False)
    peak = max(missing, key=lambda r: float(r["pred_snr"]))
    check("No usable J, highest predicted W3 S/N and observed S/N",
          (len(missing), round(float(peak["pred_snr"]), 2), round(float(peak["snr"]), 2)), (21, 3.54, .65))


def dynamics():
    sample = rows("dynamics/near_earth")
    strata = defaultdict(list)
    for r in sample:
        strata[float(r["H"]) >= 24, float(r["e"]) >= .20].append(r)

    def restoring(body, donor):
        return (float(body["a"]) - 1) * float(donor["A2"]) < 0

    toward = sum(restoring(r, r) for r in sample)
    expected = sum(sum(restoring(a, b) for a in group for b in group) / len(group)
                   for group in strata.values())
    check("Near 1 au, restoring signs, conditional mean", (len(sample), toward, round(expected, 2)),
          (38, 19, 22.05))
    fits = rows("dynamics/rh120_fits", balance_nights=True)
    errors = {(r["model"], int(r["held_out_window"])): float(r["median_arcsec"]) for r in fits}
    check("RH120 campaigns worsened by feedback, June median errors",
          (sum(errors["feedback", k] > errors["smooth", k] for k in range(1, 5)),
           round(errors["smooth", 4], 2), round(errors["feedback", 4], 2)), (3, 10.83, 12.29))

    t12 = rows("dynamics/xy20_astrometry", station="T12")
    check("XY20 offsets from JPL in arcseconds",
          [round(hypot(float(r["jpl_ra"]), float(r["jpl_dec"])), 3) for r in t12], [.907, .960])
    forecast = rows("xy20/fits", train="other", balanced=True, n_training=77)
    rms = {r["model"]: float(r["T12_rms"]) for r in forecast}
    omitted, = rows("xy20/held_out", coverage="other", by="station", omitted=291, model="phase")
    check("T12 RMS for steady, drift, phase and phase without station 291",
          [round(x, 3) for x in (rms["steady"], rms["drift"], rms["phase"], float(omitted["T12_rms"]))],
          [.930, .239, .092, 1.092])
    control = rows("xy20/clock_control", method="all")
    between = [r for r in control if r["utc"][11:16] in ("09:56", "09:57")]
    check("2020 FJ4 offsets, shift predicted by 29 s clock error",
          [(round(hypot(float(r["east"]), float(r["north"])), 3), round(29 * float(r["speed"]), 2))
           for r in between], [(.277, 11.18), (.254, 11.19)])


if __name__ == "__main__":
    infrared()
    dynamics()
