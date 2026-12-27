"""Reconcile selected timing claims against tracked tables without fitting new models."""
import csv
from math import hypot, isclose
from pathlib import Path
from statistics import mean, median

ROOT = Path(__file__).resolve().parents[1]


def rows(name, **filters):
    with (ROOT / f"{name}.csv").open(encoding="utf-8", newline="") as stream:
        return [r for r in csv.DictReader(stream)
                if all(r[k] == str(v) for k, v in filters.items())]


def one(name, **filters):
    record, = rows(name, **filters)
    return record


def kepler():
    target = one("dropped/hosts", kepler_name="Kepler-718 b")
    a, b = sorted(rows("dropped/early_events", kepid=target["kepid"]), key=lambda r: float(r["time"]))
    dt = float(b["time"]) - float(a["time"])
    period = float(target["koi_period"])
    assert a["channel"] == b["channel"] == "29" and round(dt / period) == 26
    assert round(abs(dt - 26 * period) * 1440, 2) == 11.71
    windows = rows("dropped/windows")
    assert len(windows) == 8 and sum(int(r["cycles"]) for r in windows) == 599
    original = [r for r in windows if int(r["cycles"]) > 0]
    full = rows("dropped/all_eight")
    forecasts = rows("dropped/forecast")
    assert len(original) == 6 and all(r in full for r in original)
    assert len(full) == len({r["kepid"] for r in full}) == len(forecasts) == 8
    for r, f in zip(full, forecasts):
        assert (r["kepid"], r["phase"], r["original_channel"]) == (f["kepid"], f["phase"], f["channel"])
    totals = ("outside", "window", "cycles", "matches", "clean", "partial_020", "complete_020")
    assert [sum(int(r[k]) for r in full) for k in totals] == [102922, 2045, 715, 0, 672, 672, 0]
    assert not rows("dropped/remainder_events")
    for kic, counts in ((9166862, [15619, 270, 95, 0, 87, 87, 0]), (9643874, [7733, 62, 21, 0, 21, 21, 0])):
        r = one("dropped/all_eight", kepid=kic)
        assert [int(r[k]) for k in totals] == counts
        coverage = rows("dropped/remainder_coverage", kepid=kic)
        assert sorted(int(c["quarter"]) for c in coverage) == list(range(10, 18))
        usable = [c for c in coverage if c["status"] == "ok" and c["channel"] != r["original_channel"]]
        assert len(usable) == int(r["quarters"])
        assert sum(int(c["outside_n"]) for c in usable) == counts[0]
        assert all(int(c["outside_match"]) == 0 for c in usable)
    later = one("dropped/windows", kepid=target["kepid"])
    assert [int(later[k]) for k in ("channels", "cycles", "clean", "partial_020", "complete_020")] == [3, 202, 193, 193, 0]

    swaps = one("offaxis/swaps", sign=1, frame="sky")
    assert (int(swaps["passes"]), int(swaps["forecasts"]), round(float(swaps["null_mean"]), 2)) == (2, 49, 1.87)
    sky = rows("offaxis/validation", sign=1, frame="sky", repeated=1)
    detector = rows("offaxis/validation", sign=1, frame="detector", repeated=1)
    def channels(records):
        return {r["kepid"]: [r[f"ch{i}"] for i in range(4)] for r in records}
    assert channels(sky) == channels(detector) and len(sky) == 2
    assert channels(sky)["6849046"] == ["39", "63", "47", "23"]
    assert not rows("offaxis/return_images", match=1)
    fifth = one("offaxis/extra_images", match=1)
    forecast = one("offaxis/forecast", kepid=6849046, sign=1, frame="sky")
    assert fifth["kepid"] == forecast["kepid"] and fifth["channel"] == forecast["ch1"] == "63"
    assert round(hypot(*(float(fifth[k]) - float(forecast[k]) for k in ("east", "north"))), 2) == 1.17
    print("Kepler: 11.71 min miss, 0/715 windows across eight stars, including the first 599. Fifth field match reused channel 63.")


def tess():
    survey = rows("shutterloss/survey")
    assert [sum(int(r[k]) for r in survey) for k in ("samples", "optical_dips", "lost_dips")] == [10001760, 12, 0]
    for cadence in (10123685, 10126981):
        # The table stores deficits, so positive means dimmer.
        for tic, sign in ((64836837, 1), (331034236, -1)):
            r = one("shutterloss/motion_trials", tic=tic, cadence=cadence)
            assert sign * float(r["prediction"]) >= 0.5 * sign * float(r["measured"]) > 0
    peaks = [r for stage in ("first", "later")
             for r in rows(f"quality512/{stage}_peaks", sign=1, supported=1)]
    flagged = [r for r in peaks if r["quality"] == "512"]
    assert (len(peaks), len(flagged), sum(r["fast_flagged"] == "0" for r in flagged)) == (247, 83, 60)
    visits = [r for r in rows("heatfront/transfer/visits", case="main") if float(r["scale_ratio"]) >= 1.01]
    assert len(visits) == 12 and len({r["name"] for r in visits}) == 3
    assert max(abs(float(r["angle"])) for r in visits) < 13
    print("TESS: four motion predictions met the half-amplitude cut. 83/247 peak bins had flag 512.")


def patterns():
    hd = "267537284"
    parity = one("chaos/joint_optical/validation", code_pair=True)
    assert parity["TICID"] == hd and parity["joint"] == "False"
    actual = [parity["sector_a"], parity["sector"]]
    periods = rows("chaos/grammar_optical/periods", TICID=hd)
    assert [r["sector"] for r in sorted(periods, key=lambda x: x["stage"])] == actual == ["34", "89"]
    assert all(float(r["residual"]) > 0.025 for r in periods)
    control = one("chaos/grammar_optical/old_B_controls", TICID=hd, sector=89)
    assert control["clear"] == "False" and int(control["fourier_ge"]) == 5
    clear = rows("chaos/grammar_optical/periods", stage="B", clear=True)
    still = {r["TICID"] for r in clear if float(r["residual"]) >= 0.025}
    masked = rows("chaos/grammar_transits/targets", selective=True)
    assert len(clear) == 17 and len(still) == 3 and still <= {r["TICID"] for r in masked}
    words = rows("chaos/joint_optical/words")
    sectors = {r["sector"] for r in words}
    assert len(sectors) == 6 and sectors.isdisjoint(actual)
    constant = mixed_even = mixed_odd = 0
    for r in words:
        word, n = r["word"], int(r["count"])
        if word in ("000000", "111111"):
            constant += n
        elif word.count("1") % 2:
            mixed_odd += n
        else:
            mixed_even += n
    assert (constant, mixed_even, mixed_odd) == (537, 76, 92)

    full = rows("chaos/return_optical/epochs", case="full")
    assert len(full) == 56 and sum(r["weak"] == "True" for r in full) == 55
    remaining = rows("chaos/return_optical/epochs", case="period", weak=True)
    assert sorted((r["TICID"], r["sector"]) for r in remaining) == [("269762258", "66"), ("269762258", "67")]
    orbit = rows("chaos/return_optical/orbit", model="orbit", procedure="subtract")
    assert {r["sector"] for r in remaining} <= {r["sector"] for r in orbit if r["weak"] == "False"}
    print("HD 61518: both screens used sectors 34 and 89. At six other visits 537/705 words were constant.")


def eclipses():
    veil = "transitfront/veil"
    visits = rows(f"{veil}/depths", halo=False, origin="depth")
    for star, count, gaps in (("direct", 6, [2.9, 2.2]), ("giant", 2, [15.7, 15.5])):
        gaia = rows(f"{veil}/{star}_gaia")
        sample = [r for r in visits if r["star"] == star]
        assert sum(float(r["stress_gap"]) > 0 for r in sample) == count
        for band, gap in enumerate(gaps, 1):
            r = max((x for x in sample if int(x["band"]) == band), key=lambda x: float(x["g"]))
            t = float(r["mjd"])
            near = [x for x in gaia if abs(float(x["mjd"]) - t) <= 91.3]
            assert isclose(median(float(x["g"]) for x in near), float(r["g"]), abs_tol=1e-8)
            assert round(min(abs(float(x["mjd"]) - t) for x in near), 1) == gap
            visit = one(f"{veil}/visits", star=star, band=band, halo=False, mjd=r["mjd"])
            assert float(visit["depth"]) == float(r["y"]) < float(r["forecast"])
    # Steady fractions needed to dilute a predicted magnitude change to the observed one.
    def loss(mag):
        return 1 - 10 ** (-0.4 * float(mag))

    for band, expected in (("1", 56), ("2", 57)):
        same = [r for r in visits if r["star"] == "direct" and r["band"] == band]
        dilution = max(1 - loss(r["y"]) / loss(r["forecast"]) for r in same)
        assert round(100 * dilution) == expected
    assert one(f"{veil}/audit", drop_2011=True, stack=True)["allowed_0.02"] == "86"
    pairs = rows("transitfront/farside/color", i_pass=True)
    assert len(pairs) == 2 and all(r["covered"] == "True" and r["v_pass"] == "False" for r in pairs)
    cuts = dict(id="OGLE-SMC-ECL-01194", band="I", clock="IV")
    a, b = (one(f"transitfront/farside/{x}", **cuts) for x in ("history", "old_profiles"))
    assert [round(float(r["e2"]) * 100, 2) for r in (a, b)] == [2.15, 0.29]
    annulus = rows("transitfront/annulus/reserve", event="KMT-2024-BLG-0671")
    assert {r["part"]: round(float(r["center"]), 3) for r in annulus} == {
        "AS_before": 0.472, "C_after": 0.452, "C_before": 0.062, "AS_after": -0.142, "V": -0.066}
    noise = {r["method"]: -float(r["estimate"]) / float(r["sigma"])
             for r in rows("limbpair/noise_pairs", pair="validation")}
    assert [round(noise[k], 2) for k in ("primary", "propagated", "gls")] == [0.74, 0.23, -0.69]
    print("Deepest matches, nearest Gaia gaps in days: 2.9/2.2 and 15.7/15.5. Both OGLE color tests failed.")


def phase():
    visits = rows("chaos/oh_sixty/visits", track="line")
    assert len(visits) == 9
    corr = [round(mean(float(r[k]) for r in visits), 3) for k in ("r0", "r1")]
    assert corr == [0.006, -0.024]
    blocks = [one(f"chaos/pulsar_map/{block}_score") for block in "GHI"]
    assert [round(float(r["projected"]), 3) for r in blocks] == [0.491, 0.090, 0.037]
    print("W3(OH) lag correlations +0.006 and -0.024. B1642-03 phase scores 0.491, 0.090 and 0.037.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O to enable assertions.")
    kepler()
    tess()
    patterns()
    eclipses()
    phase()
