"""One fixed pair of epochs. Run --extract first only to rebuild the 20 measurements."""
from argparse import ArgumentParser
from pathlib import Path
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent
SCANS = ["63976a", "63980a"]


def extract():
    from fetch import fetch, SCR
    SCR.mkdir(exist_ok=True)
    records = pd.read_csv(ROOT / "../../redlight/manifest.csv")
    pairs = pd.read_csv(ROOT / "pairs.csv")
    pairs = pairs[(pairs.series == "MEarth") & (abs(pairs.dt_s) <= 900) & pairs.good.eq(True)]
    out = []
    for r in records[records.series != "early"].itertuples():
        fetch(r)  # check the raw series against the archive digest
        tel = int(r.series[-1])
        table = pd.DataFrame(np.loadtxt(SCR / r.series), columns=(
            "bjd mag err sec zero fwhm ellipticity airmass x y angle sky peak segment "
            "version trigger flags common corrected").split())
        rows = pairs[pairs.label.astype(int) == tel].copy()
        idx = np.abs(rows.opt_bjd.values[:, None] - table.bjd.values).argmin(axis=1)
        matched = table.iloc[idx].copy()
        np.testing.assert_allclose(matched.bjd, rows.opt_bjd, rtol=0, atol=1e-8)
        matched["tel"] = tel
        matched["scan"] = rows.scan_id.values
        matched["offset_s"] = rows.dt_s.values
        out.append(matched)
    frame = pd.concat(out)
    assert len(frame) == 20
    frame.to_csv(ROOT / "optical.csv", index=False, float_format="%.8f")


def ir():
    w = pd.read_csv(ROOT / "../../floor/target.csv").query("run == 'neo'").set_index("scan_id")
    chosen = w.loc[SCANS]
    a, b = chosen.y
    difference = b-a
    error = np.sqrt((1/chosen.w).sum())
    lag = np.diff(chosen.mjd)[0]
    day = int(chosen.mjd.iloc[0])
    assert day == int(chosen.mjd.iloc[1])
    other = w[w.mjd.astype(int) != day].sort_values("mjd")
    sep = other.mjd.values[None, :] - other.mjd.values[:, None]
    i, j = np.where(abs(sep - lag) <= 15/1440)
    controls = pd.DataFrame(dict(first=other.index[i], second=other.index[j],
                                 hours=24*sep[i, j], delta_mjy=other.y.values[j]-other.y.values[i]))
    lower = sum(abs(controls.delta_mjy) < abs(difference))
    print("W2 mJy", a, b, "difference", difference, "formal error", error,
          "percent", (b/a-1)*100, "hours", lag*24)
    print("smaller absolute changes", lower, "/", len(i), "95th percentile, mJy",
          np.quantile(abs(controls.delta_mjy), .95))
    return controls, np.sign(difference), abs(difference) > 2*error and len(i) >= 20 and lower > .95*len(i)


def optical(sign):
    d = pd.read_csv(ROOT / "optical.csv")
    d["orientation"] = np.cos(np.radians(d.angle)) < 0
    results = []
    for tel, subset in d.groupby("tel"):
        stable = len(subset[["segment", "version", "orientation"]].drop_duplicates()) == 1
        for key in ["mag", "corrected"]:
            by = subset.groupby("scan")
            for mode in ("median", "nearest"):
                if mode == "median":
                    levels = by[key].median()
                else:
                    idx = subset.offset_s.abs().groupby(subset.scan).idxmin()
                    levels = subset.loc[idx].set_index("scan")[key]
                x, y = levels.loc[SCANS]
                pct = (10**(-.4*(y-x))-1)*100
                results.append(dict(tel=tel, column=key, statistic=mode, first_mag=x, second_mag=y,
                                    flux_change_pct=pct, same_sign=np.sign(pct)==sign, stable=stable))
    return pd.DataFrame(results)


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--extract", action="store_true")
    if parser.parse_args().extract:
        extract()
    controls, sign, ir_pass = ir()
    results = optical(sign)
    print(results.to_string(index=False))
    primary = results[results.statistic == "median"]
    print("Flag:", ir_pass and primary.same_sign.all() and primary.stable.all())
    controls.to_csv(ROOT / "lags.csv", index=False, float_format="%.9f")
    results.to_csv(ROOT / "changes.csv", index=False, float_format="%.9f")
