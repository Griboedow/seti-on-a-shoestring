"""Write A forecasts before validating the fixed durations on distinct B sectors."""
import argparse
import numpy as np
import pandas as pd
from fold import DURATIONS, HERE, Visit, choose, scan, visits


def run(stage):
    a, b = visits()
    stars = pd.read_csv(HERE.parents[1] / "sync" / "forecast.csv")
    stars = stars.loc[stars.role == "discovery"].set_index("TICID")
    fixed = None
    if stage == "validate":
        fixed = pd.read_csv(HERE / "forecasts.csv").set_index(["TICID", "direction"])
        assert len(fixed) == 2*len(a) and fixed.index.is_unique
    rows = []
    for tic, row in (a if fixed is None else b).iterrows():
        durations = DURATIONS if fixed is None else fixed.loc[tic].m.dropna().astype(int).tolist()
        obs = Visit.read(row) if row.crowd >= 0.8 and durations else None
        scores = scan(obs, durations)
        coverage = {f"max_blocks_{m}": max((s["blocks"] for s in scores if s["m"] == m),
                                            default=0) for m in set(durations)}
        for direction in ("forward", "reverse"):
            m = None if fixed is None else fixed.loc[(tic, direction), "m"]
            if fixed is not None and pd.isna(m):
                result = dict(status="no_forecast")
            elif row.crowd < 0.8:
                result = dict(status="crowded")
            else:
                result = choose(scores, direction, m)
            info = dict(TICID=tic, sector=int(row.sector), pc=stars.loc[tic, "pc"],
                        crowd=row.crowd, good=len(obs.cad) if obs else np.nan,
                        direction=direction, **coverage)
            if fixed is not None:
                first = fixed.loc[(tic, direction)]
                info.update(forecast_m=m, a_status=first.status, a_score=first.score,
                            repeated=first.status == result["status"] == "pass")
            info.update(result)
            rows.append(info)
    df = pd.DataFrame(rows)
    dest = "forecasts.csv" if fixed is None else "validation.csv"
    df.to_csv(HERE / dest, index=False, float_format="%.10g")
    print(pd.crosstab(df.direction, df.status))
    print(df.groupby("direction").score.agg(["min", "median", "max"]))
    if fixed is not None:
        print("Repeated", df.groupby("direction").repeated.sum().to_dict())


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", choices=("forecast", "validate"))
    run(parser.parse_args().stage)
