"""Lock before inspecting scores, then compute or regenerate all reported statistics."""
import sys
import pandas as pd
from blocks import ROOT, NAMES, pin, check
from windows import CODE, capture, geometry, series, save
from test_lag import prior, randomization, measurements, injections

OUTPUTS = ["analysis.json","ranges.csv","channels.npz","visits.csv","quality.csv",
           "coincidence.csv","old_scores.csv","heldout.csv","trials.csv","sensitivity.csv"]


def run(create=False, raw=False):
    pin("plan.json", NAMES)
    pin("analysis.json", CODE)
    data = capture(raw, create)
    quality = save("quality", geometry(data), create)
    original, new = series(data, raw)
    old_scores, coincidence = prior(original)
    save("old_scores", old_scores, create)
    save("coincidence", coincidence, create)
    print(old_scores.to_string(index=False), flush=True)
    print(coincidence.to_string(index=False), flush=True)
    random = randomization()
    stats, visits = measurements(original, new, random)
    save("visits", visits, create)
    save("heldout", stats, create)
    print(stats.to_string(index=False), flush=True)
    eligible = bool(quality.loc[quality.field == "W3", "eligible"].all())
    veto = bool(stats.iloc[1:].passed.any())
    trials = injections(original, new, random, veto or not eligible)
    save("trials", trials, create)
    out = trials.groupby("kind", sort=False).agg(
        trials=("trial","size"), lag=("lag_pass","sum"), phase=("phase_pass","sum"),
        both=("passed","sum"), clean=("clean","sum")).reset_index()
    save("sensitivity", out, create)
    print("Geometry", eligible, "comparison veto", veto, flush=True)
    print(out.to_string(index=False), flush=True)
    pin("results.json", OUTPUTS, create)


if __name__ == "__main__":
    if "--lock" in sys.argv:
        pin("plan.json", NAMES)
        pin("analysis.json", CODE, True)
    else:
        run("--create" in sys.argv, "--raw" in sys.argv)
