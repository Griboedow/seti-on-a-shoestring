"""Recount selected candidate diagnostics from tracked tables, with no refitting."""
import csv
from itertools import combinations
from pathlib import Path
from statistics import mean

ROOT = Path(__file__).resolve().parents[1]


def rows(table, **filters):
    with (ROOT / (table + ".csv")).open(encoding="utf-8-sig", newline="") as src:
        return [r for r in csv.DictReader(src) if all(r[k] == str(v) for k, v in filters.items())]


def check(label, actual, expected):
    if actual != expected:
        raise ValueError(f"{label} gave {actual}, expected {expected}")
    print(label, actual)


def transiter():
    # Compare Gaia visit times to every K2 box, with both time axes in BKJD.
    events = rows("smear/events")
    visits = rows("gaiapair/geometry")
    gap = min(24 * abs(float(v["bkjd"]) - float(e["bkjd"])) - float(e["duration_hours"]) / 2
              for v in visits for e in events)
    check("K2 boxes, Gaia visits, closest edge (hours)", (len(events), len(visits), round(gap, 2)),
          (28, 153, 17.75))
    faint = [v for v in visits if v["star"] == "B" and v["faint"] == "True"]
    check("B dimmings, projected within 0.5 arcsec",
          (len(faint), sum(abs(float(v["along_arcsec"])) <= .5 for v in faint)), (3, 3))
    pairs = rows("scanpairs/comparisons", eligible=True)
    check("Comparison pairs, higher scatter and error together",
          (len(pairs), sum(all(float(p["near_" + k]) > float(p["far_" + k])
                               for k in ("deviation", "unc")) for p in pairs)), (30, 30))
    paired = rows("halo/paired", eligible=True)
    scales = {int(r["shift"]): (float(r["direct"]), float(r["inferred"])) for r in paired}
    direct, inferred = scales[0]
    rank = sum(d - i >= direct - inferred for d, i in scales.values())
    check("Direct, reconstructed, difference rank and denominator",
          (round(direct, 3), round(inferred, 3), rank, len(scales)), (.881, .090, 22, 4308))
    controls = rows("halo_control/results", reliable=True)
    ratios = [float(r["inferred"]) / float(r["direct"]) for r in controls]
    check("Eligible transit controls, min and max retention",
          (len(ratios), round(min(ratios), 3), round(max(ratios), 3)), (4, .473, 1.181))
    fake = rows("smear/refit", series="joint", multiplier=1)
    check("Readout injections, recovered", (len(fake), sum(int(r["refit_hit"]) for r in fake)), (256, 19))
    # Enumerate sets of viable pairs directly from the published inclination bounds.
    edges = rows("randomclock/edges", possible=True)
    check("Viable HD 139139 pairs before conflicts", len(edges), 10)
    best = 0
    for size in range(1, len(edges) + 1):
        for group in combinations(edges, size):
            if len({r[k] for r in group for k in ("first", "second")}) < 2 * size:
                continue
            if max(float(r["i_min_deg"]) for r in group) <= min(float(r["i_max_deg"]) for r in group):
                best = size
                break
        else:
            break
    null = rows("randomclock/null_counts", parts=2)
    check("Pairs, shuffles tying or beating count, total",
          (best, sum(int(r["n"]) for r in null if int(r["K"]) >= best), sum(int(r["n"]) for r in null)),
          (2, 49115, 49999))


def stellar():
    # Join by episode and quarter, avoiding dependence on file order.
    def late(name):
        return {(r["quarter"], r["episode"]): r
                for r in rows("aperture/" + name, split="late", component="contrast")}
    weights = {k: float(r["weight"]) / float(r["relative_noise_ppm"]) for k, r in late("events").items()}
    trend = late("trend_checks")
    check("Kepler-27 common contrasts", len(weights.keys() & trend.keys()), 11)
    check("Median and linear baseline (ppm)",
          [round(sum(w * float(trend[k][field]) for k, w in weights.items()) / sum(weights.values()), 2)
           for field in ("median_star_ppm", "line_star_ppm")], [646.40, 20.87])

    complete = rows("passage/late_pairs", quarter=14, kic=11361646, channel="PDCSAP_FLUX")
    missing = rows("passage/missing_trips", quarter=14)
    check("Kepler-524 Q14 departure scores by arrival coverage",
          [(len(g), round(mean(float(r["departure_z"]) for r in g), 3)) for g in (complete, missing)],
          [(14, 1.116), (8, -.935)])
    target, = rows("timing/ranked", name="Kepler-1312 b")
    fits = rows("timing/rechecked", KOI=target["KOI"], half=1, correct_other=False)
    check("Kepler-1312 b late minutes", (round(float(target["b_amplitude"]), 2),
          {r["photometry"]: round(float(r["amplitude"]), 3) for r in fits}),
          (14.21, {"sap": .305, "pdc": .023}))

    # min_r summarizes the four across-half comparisons. The report uses all six.
    winner, = rows("transits/exhaustive", A="Kepler-718 b", B="Kepler-961 b", length=7)
    profiles = rows("transits/reextracted_check", selection="all_7")
    check("Kepler-718/961 weakest correlations, original and remeasured",
          [round(min(float(v) for k, v in r.items() if k.startswith("r_")), 3)
           for r in [winner, *profiles]], [.872, .122, .150])
    alignment = rows("alignments/scores", direction="d>c")
    check("TRAPPIST-1 d behind c, windows and ppm",
          [(r["segment"], int(r["windows"]), round(float(r["mean_ppm"]))) for r in alignment],
          [("early", 12, 4571), ("late", 6, 186)])


def stellar_clocks():
    original, = rows("chaos/joint_optical/forecast", TICID=267537284)
    later, = rows("chaos/joint_optical/validation", code_pair=True)
    check("HD 61518, period change (percent)", (later["TICID"],
          round(100 * (float(later["period"]) / float(original["period"]) - 1), 1)),
          ("267537284", -27.5))
    words = rows("chaos/joint_optical/words")
    totals = [0, 0, 0]
    for r in words:
        ones = r["word"].count("1")
        totals[0 if ones in (0, 6) else 1 + ones % 2] += int(r["count"])
    check("HD 61518 constant words, mixed even, mixed odd", totals, [537, 76, 92])
    probes = rows("chaos/joint_optical/persistence", probe=True)
    check("Control durations, distinct sectors passing parity",
          (len(probes), len({r["sector"] for r in probes if r["code"] == "True"})), (24, 4))
    discoveries = rows("sync/discovery_rank")
    check("Strong GRB coincidences", (len(discoveries), sum(
        float(r["pos_score"]) >= 8 and abs(float(r["u"])) <= 2 for r in discoveries)), (625, 6))
    epochs = rows("sync/window_coverage")
    check("GRB forecasts, covered, with a strong peak", (len(epochs),
          sum(int(r["good_centres_3"]) > 0 for r in epochs), sum(int(r["n_high_any_inside"]) > 0 for r in epochs)),
          (48, 37, 0))


def radio_and_xray():
    records = rows("pilots/validation")
    hits = [r for r in records if r["eligible"] == "True" and float(r["adjusted"]) <= .05]
    check("NICER repeats, also in background and other fields", (len(records), len(hits),
          sum(max(float(r["bg_tail"]), float(r["other_tail"])) <= .05 for r in hits)), (22, 3, 3))
    shifts = rows("chaos/clock_phase/reacquired")
    check("W3 shifted fits, widest wins", (len(shifts), sum(r["width"] == "64" for r in shifts)), (798, 772))
    oh = rows("chaos/stimulated_oh/gains") + rows("chaos/stimulated_oh/new_gains")
    pools = [r for r in oh if r["group"] in ("BC", "all")]
    check("OH positive dates, pools tested, pools above threshold",
          (sum(float(r["excess"]) > 0 for r in oh if len(r["group"]) == 1), len(pools),
           sum(float(r["excess"]) >= float(r["threshold"]) for r in pools)), (7, 2, 0))
    check("FRB 20220912A best lags by burst (samples)",
          [int(r["best"]) for r in rows("chaos/repeat_sky/NRT_sky")], [21, 49, 16])
    folded = rows("chaos/repeat_sky/folded", window="sky")
    smooth = rows("chaos/repeat_sky/counterexamples", kind="smooth")
    check("FRB 20220912A lags reaching correlation cut", [int(r["above"]) for r in folded], [113, 61, 113])
    check("FRB 20220912A folded hits, smooth initial hits, smooth at 21",
          (len(folded), sum(r["fold"] == "True" for r in folded), len(smooth),
           sum(r["original"] == "True" for r in smooth), sum(r["at21"] == "True" for r in smooth)),
          (3, 0, 24, 24, 0))
    follow = [r for r in rows("chaos/repeat_frb/bursts") if r["burst"] != "1"]
    check("FRB 121102 repeats above both controls", (len(follow), sum(
        float(r["on"]) > max(float(r["max_off"]), float(r["max_scramble"])) for r in follow)), (4, 0))


if __name__ == "__main__":
    transiter()
    stellar()
    stellar_clocks()
    radio_and_xray()
