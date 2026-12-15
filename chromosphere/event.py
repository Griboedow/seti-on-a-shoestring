"""Descriptive velocity and quality tests for the strongest triplet excursion."""

import ast
import io
import zipfile

import numpy as np
import pandas as pd
from astropy.io import fits
from scipy.optimize import curve_fit

from calcium import CENTRAL, U, sample, system, weight
from flare import EVENT
from sources import (
    CA,
    GAIA,
    GAIA_QUERY,
    SOURCE_ID,
    WAVE,
    C,
    download,
    gaia,
    phase,
    tracks,
)


def shape(x, base, slope, amp, vel, width):
    return base + slope * x / 100 + amp * np.exp(-0.5 * ((x - vel) / width) ** 2)


def main():
    t, f, ids, _nccd = gaia()
    i = np.flatnonzero(ids == EVENT).item()
    p = phase(t)
    m, w = tracks(p)
    g = np.cumsum(np.r_[False, np.diff(t) > 1])
    raw, _ = sample(f, p)
    y = raw[:, :, CENTRAL]
    tap = download(
        "gdesc.csv",
        "https://gea.esac.esa.int/tap-server/tap/sync",
        {
            "request": "doQuery",
            "lang": "ADQL",
            "format": "csv",
            "query": f"select * from gaiadr4.rvs_transit_description where source_id={SOURCE_ID}",
        },
    )
    flags = pd.read_csv(tap).set_index("transit_id").loc[ids]
    sat = np.array(
        [any(x & (1 << 20) for x in ast.literal_eval(s)) for s in flags.ccd_status]
    )
    print("Saturation bit set in", sat.sum(), "retained RVS transits")
    print("Event flags", flags.loc[EVENT].to_dict())
    for name, q in [
        ("without event", ids != EVENT),
        ("without event group", g != g[i]),
        ("without saturation flags", ~sat),
    ]:
        print(name, system(p[q], y[q], g[q])[0].round(5))
    with (
        zipfile.ZipFile(download("gaia_fits.zip", GAIA, GAIA_QUERY)) as z,
        fits.open(io.BytesIO(z.read(z.namelist()[0]))) as h,
    ):
        d = h[1].data
        bad = d["index"][np.flatnonzero(d["transit_id"] == EVENT).item()].astype(int)
        print("Lower-coverage bin indices", bad)
        for c in CA:
            win = abs(C * (WAVE / c - 1) - m[i]) < 170
            assert not win[bad].any() and not win[bad - 1].any()
    # Subtract a group-weighted comparison profile omitting the event's entire group.
    ref = g != g[i]
    normal = np.average(y[ref], axis=0, weights=weight(g[ref]))
    extra = y[i] - normal
    records = []
    profile = pd.DataFrame({"velocity": U})
    for j, c in enumerate(CA):
        window = abs(U) <= 140
        params, _ = curve_fit(
            shape,
            U[window],
            extra[j, window],
            p0=[0.0, 0.0, 0.3, 0.0, 20.0],
            bounds=([-1.0, -1.0, 0.0, -120.0, 6.0], [1.0, 1.0, 1.0, 120.0, 80.0]),
        )
        rec = {
            "wavelength_nm": c,
            "peak_relative": params[2],
            "relative_kms": params[3],
            "sigma_kms": params[4],
            "bary_kms": params[3] + m[i],
            "m_kms": m[i],
            "opposite_kms": w[i],
        }
        records.append(rec)
        profile[f"excess_{c}"] = extra[j]
        profile[f"fit_{c}"] = shape(U, *params)
    result = pd.DataFrame(records)
    print(result.round(3).to_string(index=False))
    result.to_csv("event_lines.csv", index=False, float_format="%.8g")
    profile.to_csv("event_profiles.csv", index=False, float_format="%.8g")


if __name__ == "__main__":
    main()
