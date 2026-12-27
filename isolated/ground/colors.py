"""Exploratory post-lock check of separate g and r searches."""

import pandas as pd
from periods import ROOT, STARS, Trial


def run():
    rows = []
    for tic in STARS:
        for band in ["g", "r"]:
            model = Trial(tic, band=band)
            test = Trial(tic, band="r" if band == "g" else "g")
            fits = model.run()
            for u in fits:
                other = test.stats((0, u["period"], u["epoch"] - 2459000, u["duration"]))
                rows.append(
                    {
                        "tic": tic,
                        "band": band,
                        "rank": u["rank"],
                        "period": u["period"],
                        "epoch": u["epoch"],
                        "duration": u["duration"],
                        "score": u["score"],
                        "deep_nights": u["deep_nights"],
                        "eligible": u["eligible"],
                        "other_score": other["score"],
                        "other_n": other["points"],
                        "other_nights": other["deep_nights"],
                    }
                )
            print(tic, band, "complete", flush=True)
    pd.DataFrame(rows).to_csv(ROOT / "colors.csv", index=False)


if __name__ == "__main__":
    run()
