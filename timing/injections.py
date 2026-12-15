"""Two-window timing injections into real rows with the sample and weights held fixed."""

import numpy as np
import pandas as pd

from search import ROOT, SEED, TOP, population


def main():
    raw, _meta = population()
    rng = np.random.default_rng(SEED + 55)
    controls = pd.read_csv(ROOT / "controls.csv")
    threshold = float(
        controls[
            (controls.cohort == "CONFIRMED")
            & (controls.model == "spectrum")
            & (controls.test == "top10_repeated")
        ].q95.iloc[0]
    )
    rank = pd.read_csv(ROOT / "ranked.csv")
    rank = rank[rank.cohort == "CONFIRMED"]
    count = 100
    results = []
    for k in sorted(rank.KOI):
        w0, w1 = raw[k]
        other_limit = rank.loc[rank.KOI != k, "early"].nlargest(TOP).min()
        sign = 2 * rng.integers(2, size=count) - 1
        trial = np.arange(count)
        slots = [rng.integers(w.count, size=count) for w in (w0, w1)]
        scale = np.median(w0.e)
        for level in (0, 1, 2, 3, 4, 6, 8):
            success = []
            for w, spot in zip((w0, w1), slots):
                y = np.repeat(w.y[:, None], count, axis=1)
                y[w.mid[spot], trial[:, None]] += sign[:, None] * scale * level
                z = w.score(y)
                recovered = sign * z[spot, trial]
                if w is w0:
                    best = (np.argmax(abs(z), axis=0) == spot) & (
                        recovered >= other_limit
                    )
                success.append(recovered >= threshold)
            results.append(
                {
                    "KOI": k,
                    "level": level,
                    "amplitude_min": scale * level,
                    "trials": count,
                    "early_exact": sum(success[0]),
                    "late_exact": sum(success[1]),
                    "both_exact": sum(success[0] & success[1]),
                    "selected_and_repeated": sum(best & success[0] & success[1]),
                    "threshold": threshold,
                }
            )
    by_target = pd.DataFrame(results)
    by_target.to_csv(ROOT / "injected.csv", index=False, float_format="%.10g")
    all_rows = by_target.groupby("level").agg(
        {
            "amplitude_min": "median",
            "trials": "sum",
            "early_exact": "sum",
            "late_exact": "sum",
            "both_exact": "sum",
            "selected_and_repeated": "sum",
            "threshold": "first",
        }
    )
    all_rows["recovery"] = all_rows.selected_and_repeated / all_rows.trials
    all_rows.to_csv(ROOT / "recovery.csv", float_format="%.10g")
    print(all_rows.round(4).to_string())


if __name__ == "__main__":
    main()
