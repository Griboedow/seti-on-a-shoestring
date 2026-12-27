"""Offline cross-match of NEOWISE scans and later optical data."""
from pathlib import Path
import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord, get_body_barycentric
from astropy.time import Time
from astropy.constants import c
from astropy.utils import iers
from astropy import units as u

ROOT = Path(__file__).resolve().parent
iers.conf.auto_download = False


def bjd(values, origin):
    t = Time(values, format="mjd" if origin == "earth" else "jd", scale="utc")
    n = SkyCoord(91.3751525, 60.8194011, unit="deg").cartesian
    return t.tdb.jd + (get_body_barycentric(origin, t).dot(n) / c).to_value(u.day)


def compute():
    scans = pd.read_csv(ROOT / "../../floor/target.csv").query("run == 'neo'")
    ir = bjd(scans.mjd.values, "earth")
    assert len(ir) == 289
    optical = pd.read_csv(ROOT / "mearth.csv.gz")
    v = pd.read_csv(ROOT / "../ground/lhs_v.csv")
    v["bjd"] = bjd(v.hjd.values, "sun")
    tess = pd.read_csv(ROOT / "../../tides/sectors.csv").query("variant == 'standard'")
    summary, close = [], []

    def measure(name, rows, left, right, labels, keep=False):
        delta = np.maximum(left - ir[:, None], ir[:, None] - right) * 86400
        i, j = np.unravel_index(delta.argmin(), delta.shape)
        item = dict(series=name, epochs=len(rows), nearest_scan=scans.scan_id.iloc[i],
                    nearest_label=str(labels[j]), nearest_seconds=delta[i, j])
        for seconds, tag in [(900, "15min"), (3600, "1h"), (86400, "1d")]:
            item["pairs_" + tag] = int((delta <= seconds).sum())
            item["scans_" + tag] = int((delta <= seconds).any(axis=1).sum())
            # Sorted range check, independent of the pairwise matrix.
            lo = np.searchsorted(np.sort(right), ir - seconds/86400)
            hi = np.searchsorted(np.sort(left), ir + seconds/86400, side="right")
            np.testing.assert_array_equal(hi-lo, (delta <= seconds).sum(axis=1))
        summary.append(item)
        if keep:
            for a, b in zip(*np.where(delta <= 3600)):
                close.append(dict(series=name, scan_id=scans.scan_id.iloc[a], ir_bjd=ir[a],
                                  label=str(labels[b]), opt_bjd=left[b], dt_s=(left[b]-ir[a])*86400,
                                  optical_s=rows.seconds.iloc[b] if name != "ASAS-SN" else np.nan,
                                  good=rows.good.iloc[b] if name != "ASAS-SN" else np.nan))

    for name, x in [("MEarth", optical), ("MEarth_good", optical[optical.good]),
                    ("ASAS-SN", v)]:
        measure(name, x, x.bjd.values, x.bjd.values,
                x.camera.values if name == "ASAS-SN" else x.tel.values, name != "MEarth_good")
    measure("TESS_spans", tess, tess.start.values, tess.end.values, tess.sector.values)
    assert summary[-1]["scans_1d"] == 0
    return pd.DataFrame(summary), pd.DataFrame(close)


if __name__ == "__main__":
    result, pairs = compute()
    print(result.to_string(index=False))
    print(pairs.head(12).to_string(index=False))
    result.to_csv(ROOT / "summary.csv", index=False, float_format="%.6f")
    if len(pairs):
        pairs.to_csv(ROOT / "pairs.csv", index=False, float_format="%.9f")
