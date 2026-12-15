"""Offline aggregate checks, with optional fresh in-memory extraction of Figure 4."""
import argparse
from bisect import bisect_right
import json
from math import hypot, isclose, sqrt
from statistics import correlation, mean
from lock import HERE, SHA, implementation, pin

RECORDS = ["implementation.json", "extraction.json", "measurements.json", "sensitivity.json"]


def require(test, label):
    if not test:
        raise ValueError(f"Check failed for {label}")


def near(x, y, label, tol=2e-8):
    require(isclose(x, y, rel_tol=tol, abs_tol=tol), label)


def aggregate():
    implementation()
    pin("records", RECORDS)
    source, results, scans = [json.loads((HERE / f).read_text()) for f in RECORDS[1:]]
    require(source["manuscript"] == SHA and set(source["axes"]) == set("abcd"), "source")
    require(set(source["traces"]) == {"U", "V", "Ra", "Rb", "A", "B", "X", "Y"}, "path IDs")
    for key, row in source["traces"].items():
        n = 1252 if key in ("A", "B") else 1253
        require(row["vertices"] == n and len(row["xy_digest"]) == 64, "vertex provenance")
        a, b = row["support_ms"]
        near((b-a)/(n-1), row["mean_step_ms"], "grid scale")
        require(a < 276 and b > 524 and row["min_step_ms"] > 0, "support")
    for mode in ("primary", "earlier", "later", "nearest", "synthetic", "quantized"):
        d = results[mode]
        e = d["errors"]
        near(e["correlation"], -d["opposed"]["test_corr"], "residual sign")
        near(e["sum_rms"], d["sum"]["test_rms"], "sum vs residual RMS")
        near(e["sum_rms"]**2, e["x_rms"]**2 + e["y_rms"]**2 + 2*e["cross_product"], "cross term")
        near(e["ratio"], e["sum_rms"]/hypot(e["x_rms"], e["y_rms"]), "ratio")
        near(d["sum"]["train_offset"], d["error_X"]["train_offset"] +
             d["error_Y"]["train_offset"], "offset identity")
        for key, passed in d["passes"].items():
            expected = d[key]["test_rms"] <= .015 and (key == "sum" or d[key]["test_corr"] >= .99)
            require(passed == expected, "fixed decision")
        if mode in ("synthetic", "quantized"):
            require(all(d["passes"].values()), "synthetic control")
    require(len(scans["best"]) == len(scans["probes"]) == 16, "lag checks")
    for key, probe in scans["probes"].items():
        require({r["lag_ms"] for r in probe} == {-18., -.2, 0., .2, 18.}, "requested probes")
        chosen = scans["best"][key]
        require(chosen["train_rms"] <= min(r["train_rms"] for r in probe)+1e-9, "training choice")
        if key in results["primary"]:
            zero = next(r for r in probe if r["lag_ms"] == 0.)
            near(zero["unit_gain_rms"], results["primary"][key]["test_rms"], "zero-lag RMS")
    for rows in results["timing"].values():
        require(set(rows) == {"40", "50", "60"}, "timing fractions")
        for row in rows.values():
            require(row["slot_span"] >= row["n"]-1 and
                    row["fitted_phase_rms_ms"] <= row["nominal_phase_rms_ms"], "clock fit")
    return results, scans


def direct(traces, results, scans):
    # Recompute the principal comparisons using scalar interpolation and sums.
    def point(pair, t):
        x, y = pair
        i = bisect_right(x, t)
        return float(y[i-1]+(y[i]-y[i-1])*(t-x[i-1])/(x[i]-x[i-1]))
    pairs = {k: [] for k in ("local_X", "local_Y", "command_A", "command_B", "sum")}
    for start in (300., 425.):
        for i in range(375):
            t = start+(2*i+1)/10
            a, b, u, v, ra, rb, x, y = [point(traces[key], t) for key in
                                        ("A", "B", "U", "V", "Ra", "Rb", "X", "Y")]
            for k, item in zip(pairs, [(x, ra-v), (y, rb-u), (a, ra-u), (b, rb-v), (x+y, a+b)],
                               strict=True):
                pairs[k].append(item)
    for k, rows in pairs.items():
        obs, pred = zip(*rows[375:])
        shift = 0. if k.startswith("local") else mean(y-x for y, x in rows[:375])
        error = sqrt(mean((y-x-shift)**2 for y, x in rows[375:]))
        near(error, results["primary"][k]["test_rms"], "direct interpolation")
        near(correlation(obs, pred), results["primary"][k]["test_corr"], "direct correlation")
        y, x = zip(*rows[:375])
        mx, my = mean(x), mean(y)
        b = sum((a-mx)*(c-my) for c, a in rows[:375]) / sum((a-mx)**2 for a in x)
        a = my-b*mx
        zero = next(r for r in scans["probes"][k] if r["lag_ms"] == 0)
        near(a, zero["coefficients"][0], "signed intercept")
        near(b, zero["coefficients"][1], "signed gain")

    # Use native half-height crossings instead of the interpolated peak finder.
    for key in ("A", "B"):
        t, y = traces[key]
        threshold = .5*(max(y)+min(y))
        hi = y >= threshold
        crossings = []
        for i in range(1, len(t)):
            if hi[i] != hi[i-1]:
                v = float(t[i-1] + (threshold-y[i-1])*(t[i]-t[i-1])/(y[i]-y[i-1]))
                crossings.append((bool(hi[i]), v))
        centers = [(l+r)/2 for (up, l), (_, r) in zip(crossings, crossings[1:])
                   if up and l > 276 and r < 524]
        row = results["timing"][key]["50"]
        require(len(centers) == row["n"], "native pulse count")
        indices = [0]
        for lo, hi in zip(centers, centers[1:]):
            indices.append(indices[-1]+max(1, round((hi-lo)/12.5)))
        slope = (sum((i-mean(indices))*v for i, v in zip(indices, centers)) /
                 sum((i-mean(indices))**2 for i in indices))
        require(abs(slope-row["fitted_step_ms"]) < .001, "native pulse spacing")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--raw", action="store_true", help="Re-extract and verify all measurements.")
    parser.add_argument("--fetch", action="store_true", help="Fetch the PDF into memory if needed.")
    args = parser.parse_args()
    saved, scans = aggregate()
    print("Verified input and output hashes, calibrated supports, closure algebra, controls and lag checks.")
    if args.raw or args.fetch:
        from study import run
        traces, _ = run(fetch=args.fetch)
        direct(traces, saved, scans)
        print("Replayed all Figure 4 aggregates, signed fits and native crossing checks from the PDF.")
