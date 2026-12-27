"""Recount selected archived results in radio.md. Python 3.10+, offline."""
import csv
import json
from math import sqrt
from pathlib import Path
from statistics import correlation, median, variance

ROOT = Path(__file__).resolve().parents[1]


def rows(name, **filters):
    with (ROOT / f"{name}.csv").open(encoding="utf-8", newline="") as stream:
        return [r for r in csv.DictReader(stream)
                if all(r[k] == v for k, v in filters.items())]


def check(label, actual, expected):
    if actual != expected:
        raise ValueError(f"{label} gave {actual}, expected {expected}")
    print(label, actual)


def radio():
    off = rows("offcheck/verdicts", test="both")
    check("Comparison ranks of one", sorted(r["candidate"] for r in off if r["rank"] == "1"),
          [f"mlc{i}" for i in range(3, 9)])
    # Form the maximum over six pointings and both replay frames at each offset.
    maxima = {}
    for r in rows("revisit/translations"):
        maxima.setdefault(r["offset_hz"], []).extend(float(r[f"scan_{i}"]) for i in range(6))
    check("MLc1 translations by frame and scan", (len(maxima), {len(x) for x in maxima.values()}),
          (457, {12}))
    check("MLc1 placements reaching the observed maximum",
          sum(max(x) >= max(maxima["0"]) for x in maxima.values()), 26)
    sky = rows("revisit/measurements", frame="sky")
    check("MLc1 target responses in percent",
          [round(100 * float(r["amplitude"]), 2) for r in sky if r["source"] == "HIP13402"],
          [-0.02, -1.66, -0.27])
    check("MLc1 largest response", max(sky, key=lambda r: float(r["amplitude"]))["source"],
          "HIP12038")
    replay, = rows("revisit/sensitivity", frame="sky", scale="1.0")
    free, = rows("trace/sensitivity", group="free", fraction="1.0000000")
    check("MLc1 sky replay and unknown-offset copy recovery",
          (int(replay["passed"]), int(replay["trials"]), int(free["n_recovered"]), int(free["n"])),
          (445, 456, 2, 816))
    comb = rows("multiplets/comb")
    check("HIP 4845 distinct harmonics in comparison scans",
          [len({r["harmonic"] for r in comb if r["name"] == hip})
           for hip in ("HIP4044", "HIP4137", "HIP4276")], [12, 13, 11])
    for part, pairs, wins in [("fit", 16, 16), ("third", 8, 2)]:
        scans = rows(f"hydroxyl/{part}_scans", orbit="19463", frequency_hz="1665581480")
        scores = {r["key"]: float(r["score"]) for r in scans}
        keys = [r["key"] for r in scans if r["source"] == "HIP114622"]
        contrasts = [scores[k] - scores[k[:-1] + str(int(k[-1]) + 1)] for k in keys]
        check(f"HD 219134 b {part} pairs and positive contrasts",
              (len(keys), sum(x > 0 for x in contrasts)), (pairs, wins))
    dips = rows("southern/deficit", frame="joint", series="contrast")
    check("Fomalhaut contrast ranks", {r["sample"]: int(r["lower_rank"]) for r in dips},
          {"original": 4, "last": 15983})
    for star, wins in [("HIP112190", 2), ("HIP68469", 3)]:
        visits = [r for r in rows("chaos/grammar_radio/recheck", star=star)
                  if int(r["scan"]) % 2 == 0]
        check(f"{star} rule passes", (sum(int(r["passes"]) for r in visits), len(visits)), (wins, 3))
    groups = rows("chaos/gj180", injected_rms="0.0")
    check("GJ 180 positive wins", sum(float(r["target"]) > max(0, float(r["control"]))
                                       for r in groups), 2)
    flat = [r for r in rows("heatfront/steady/limits") if r["flat"]]
    excluded = sorted(r["name"] for r in flat if float(r["flat"]) < .5)
    check("Steady half-flux exclusions", (len(flat), excluded),
          (31, ["BD+18 1512", "HD 295290", "V402 Hya"]))


def pulsars():
    base = "pulsekeys/intervals/"
    scored = rows(base + "search/scores")
    check("Interval screen", (len(scored), [r["name"] for r in scored if r["passed"] == "1"]),
          (124, ["J1643-4505"]))
    profile = rows(base + "instrument/profile")
    check("Neighbor correlation after published alignment",
          round(correlation([float(r["may_off"]) for r in profile],
                            [float(r["november_aligned"]) for r in profile]), 3), .986)
    masked = rows(base + "search/masked")
    check("Fraction of post-pulse variance removed",
          round(1 - variance(float(r["post_residual"]) for r in masked)
                / variance(float(r["post"]) for r in masked), 3), .519)
    trials = rows(base + "search/replica")
    check("Periodic replicas", (sum(int(r["passed"]) for r in trials), len(trials)), (210, 512))
    parity = rows("pulsechecks/profile", test="sky")
    check("J0953+0755 positive blocks and sum within tolerance",
          [(int(r["positive"]), abs(float(r["median_S"])) < .2 * abs(float(r["median_D"])))
           for r in parity], [(63, False), (61, False)])
    fringe = rows("radiofront/splitter/faraday", band="UHF")
    check("J1839-0756 fringe minus pulse in rad/m^2",
          [float(r["peak"]) - float(r["pulse_rm"]) for r in fringe], [-216.75, -217.5])


def optical():
    z = [float(r["planet_z"]) for r in rows("repeat/contributions")]
    check("GJ 1214 b nights, positive and stacked score",
          (len(z), sum(x > 0 for x in z), round(sum(z) / sqrt(len(z)), 2)), (73, 37, -.37))
    for part, expected in [("early", 10.61), ("late", .88)]:
        flux = [float(r["PDCSAP_FLUX"]) for r in rows(f"glint/{part}_sectors", j="241")
                if r["PDCSAP_FLUX"]]
        check(f"pi Men c {part} ppm", round(median(flux), 2), expected)
    for name, amplitude, expected in [("checked", "0.0", 0), ("injections", "0.0003", 3)]:
        # ESPRESSO has a zero-night K2-18 placeholder. Its test used CARMENES.
        clocks = [r for prefix in ("", "carmenes_")
                  for r in rows(f"prism/{prefix}{name}", amplitude=amplitude, split="all")
                  if int(r["n"]) > 0]
        check(f"Optical combs {name}", (len(clocks), sum(int(r["n"]) for r in clocks),
              sum(r["passed"] == "True" for r in clocks)), (3, 230, expected))
    for mask, expected in [("original_dip", 8), ("added_dip", 0)]:
        tests = rows("clockwork/control_tests", model=mask)
        check(f"TOI-1408 controls {mask}", (sum(r["passes"] == "True" for r in tests),
              len({r["tic"] for r in tests})), (expected, 12))
    oxygen = rows("debrisoxygen/primary")
    check("Nominal oxygen deficits and cases clearing 95 percent",
          (len(oxygen), sum(float(r["budget1"]) < 1 for r in oxygen),
           sum(float(r["excess1"]) >= .95 for r in oxygen)), (17, 6, 0))
    budget = rows("debrisoxygen/audit_oxygen", atmosphere="I", settling="legacy")
    check("WD 1425+540 capacity percentages by carbon allowance",
          {r["with_C"]: round(100 * float(r["capacity"])) for r in budget},
          {"False": 34, "True": 72})
    check("PG 1225-079 margins with overshoot",
          {(r["element"], r["iron"]): round((float(r["contrast"]) - float(r["upper1"]))
            / float(r["sigma"]), 2) for r in rows("debrisoxygen/audit_pg", model="ov1")},
          {("Ca", "unused"): 2.51, ("Ti", "adopted"): 2.49, ("Ti", "UV"): 1.16})


def archive():
    check("3I/ATLAS all-beam harmonic matches", len(rows("radio/beam_check", harmonic="37",
          beams="64", nbeam="64")), 3)
    gaps = []
    for r in json.loads((ROOT / "bursts/followup.json").read_text(encoding="utf-8")):
        t = r["arrival_ms"][r["anchor"]:]
        gaps.append(round(t[4] - t[3], 3))
    check("Fourth FRB intervals in ms", gaps, [12.594, 7.769])


if __name__ == "__main__":
    radio()
    pulsars()
    optical()
    archive()
