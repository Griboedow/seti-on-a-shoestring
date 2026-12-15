"""Separate day-resolution sensitivity check with the three-day peaks fixed."""
import hashlib
import io

import numpy as np
import pandas as pd
from astropy.io import fits

import match
import monitor as mon


def daily_bins():
    raw = mon.acquire(mon.ASM_URL, False)
    assert hashlib.sha256(raw).hexdigest() == mon.ASM_SHA
    df = pd.DataFrame(dict(mjd=mon.START + np.arange(3*mon.BINS) + .5))
    with fits.open(io.BytesIO(raw)) as hd:
        h, x = hd[1].header, hd[1].data
        day = np.floor(x["TIME"] + h["MJDREFI"] + h["MJDREFF"]).astype(int) - mon.START
        good = (np.isfinite(x["RATE"]) & np.isfinite(x["ERROR"]) & (x["ERROR"] > 0) &
                (x["TIMEDEL"] >= 30) & (x["RDCHI_SQ"] >= 0) & (x["RDCHI_SQ"] <= 2))
        band = np.char.strip(x["BAND"])
        for k in "BC":
            use = good & (band == k)
            g = pd.DataFrame(dict(day=day[use], v=x["RATE"][use].astype(float),
                                  q=x["ERROR"][use].astype(float)**2)).groupby("day")
            n = g.size()
            df[k] = g.v.median().where(n >= 3)
            df[k+"_err"] = (1.253*np.sqrt(g.q.sum())/n).where(n >= 3)
    t, v, err, flag, exp = np.loadtxt(io.BytesIO(mon.acquire(mon.BAT_URL, False)),
                                      usecols=(0, 1, 2, 7, 8)).T
    valid = ((t >= 53700) & (t < mon.START + 3*mon.BINS) & (flag == 0) &
             np.isfinite(v) & np.isfinite(err) & (err > 0) & np.isfinite(exp) & (exp > 0))
    df["BAT"] = pd.Series(v[valid], index=t[valid].astype(int) - mon.START)
    return df


def history(df):
    for k in (6, 12, 24):
        df[f"lag{k}"] = df.B.shift().rolling(k, min_periods=k//2).mean()
    future = df.B.iloc[::-1].shift().rolling(12, min_periods=6).mean().iloc[::-1]
    df["trend"] = future - df.lag12
    return df


def select(df):
    table = pd.read_csv(mon.HERE / "coverage.csv")
    df = history(df.copy())
    records, checks = [], []
    for row in table.itertuples():
        t, peak = row.peak_mjd, row.peak_B
        good = (df.mjd.between(row.first, row.last) & (abs(df.mjd - t) >= 9) &
                df.B.between(peak*.10, peak*.75) & (df.B >= 4*df.B_err) &
                df[["lag6", "lag12", "lag24"]].notna().all(axis=1))
        early = df[good & (df.mjd < t)]
        late = df[good & (df.mjd > t)]
        ids = match.pair(early.B.to_numpy(), late.B.to_numpy())
        checks.append(dict(year=row.year, eligible_early=len(early), eligible_late=len(late), pairs=len(ids)))
        for ordinal, (i, j) in enumerate(ids, 1):
            a, b = early.iloc[i], late.iloc[j]
            records.append(dict(year=row.year, pair=ordinal, early=a.mjd, late=b.mjd,
                                early_B=a.B, late_B=b.B, factor=max(a.B/b.B, b.B/a.B),
                                directed=bool(a.trend > 0 and b.trend < 0)))
    return pd.DataFrame(records), pd.DataFrame(checks)


if __name__ == "__main__":
    mon.lock("daily_lock.json", ["daily_plan.md", "coverage.csv", "match.py", "daily.py"])
    mon.save("daily_bins.csv", daily_bins())
    pairs, info = select(pd.read_csv(mon.HERE / "daily_bins.csv", usecols=["mjd", "B", "B_err"]))
    mon.save("daily_pairs.csv", pairs)
    mon.save("daily_coverage.csv", info)
    print(info.to_string(index=False))
