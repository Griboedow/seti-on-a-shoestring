"""Make a single pairing table using only ASM B, its errors and event windows."""
import numpy as np
import pandas as pd
from scipy.optimize import linear_sum_assignment

import monitor as mon

EVENTS = {1998: (50500, 51300, 50873.5), 2002: (52250, 52850, 52495.5),
          2004: (53000, 53600, 53303.4), 2006: (53778, 53886, None),
          2007: (53950, 54449, 54152.8), 2008: (54500, 54749, None),
          2009: (54800, 55049, None), 2010: (55050, 55700, 55308.2)}


def pair(before, after):
    cost = abs(np.subtract.outer(np.log(before), np.log(after)))
    bad = cost > np.log(1.10)
    r, c = linear_sum_assignment(np.where(bad, 1e6, cost))
    return [(i, j) for i, j in zip(r, c) if not bad[i, j]]


def history(df):
    for k in (2, 4, 8):
        df[f"lag{k*3}"] = df.B.shift().rolling(k, min_periods=k//2).mean()
    future = df.B.iloc[::-1].shift().rolling(4, min_periods=2).mean().iloc[::-1]
    df["trend"] = future - df.lag12
    return df


def selection(df):
    df = history(df.copy())
    records, checks = [], []
    median = df.B.rolling(3, center=True, min_periods=2).median()
    for year, (start, end, anchor) in EVENTS.items():
        window = df.mjd.between(start, end)
        search = window & df.B.notna()
        if anchor is not None:
            search &= abs(df.mjd - anchor) <= 75
        peak = median[search].idxmax()
        t, value = df.loc[peak, "mjd"], median[peak]
        good = (window & (value > 0) & (abs(df.mjd - t) >= 9) &
                df.B.between(value*.10, value*.75) & (df.B >= 4*df.B_err) &
                df[["lag6", "lag12", "lag24"]].notna().all(axis=1))
        early = df[good & (df.mjd < t)]
        late = df[good & (df.mjd > t)]
        ids = pair(early.B.to_numpy(), late.B.to_numpy())
        checks.append(dict(year=year, first=start, last=end, peak_mjd=t, peak_B=value,
                           eligible_early=len(early), eligible_late=len(late), pairs=len(ids)))
        for ordinal, (i, j) in enumerate(ids, 1):
            a, b = early.iloc[i], late.iloc[j]
            records.append(dict(year=year, pair=ordinal, early=a.mjd, late=b.mjd,
                                early_B=a.B, late_B=b.B, factor=max(a.B/b.B, b.B/a.B),
                                directed=bool(a.trend > 0 and b.trend < 0)))
    return pd.DataFrame(records), pd.DataFrame(checks)


if __name__ == "__main__":
    df = pd.read_csv(mon.HERE / "bins.csv", usecols=["mjd", "B", "B_err"])
    pairs, info = selection(df)
    mon.save("pairs.csv", pairs)
    mon.save("coverage.csv", info)
    print(info.to_string(index=False))
