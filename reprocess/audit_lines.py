"""Descriptive spatial-background and profile checks after the locked line test."""

import numpy as np
import pandas as pd

from line_tools import LITHIUM, C
from lines import FOCUS, ROOT, analyze, assess, read_product, save


def near_background(table, raw):
    outputs = {k: [] for k in (1, 3, 5)}
    names = []
    for (_, r), (w, f, _, v, info) in zip(table.iterrows(), raw):
        with read_product(r.sky, r.sky_sha256) as sky:
            setup = sky[1].data
            ra0, dec0 = 100.096208, 9.461749
            dist = 60 * np.hypot(
                (setup["RA"] - ra0) * np.cos(np.deg2rad(dec0)), setup["DEC"] - dec0
            )
            order = np.argsort(dist)
            h = sky[0].header
            x = 10 * (
                h["CRVAL2"]
                + (np.arange(sky[0].data.shape[0]) + 1 - h["CRPIX2"]) * h["CDELT2"]
            )
            vgrid = info["velocity_grid_kms"]
            x *= np.sqrt((1 + vgrid / C) / (1 - vgrid / C))
            for n, collection in outputs.items():
                selected = order[:n]
                bg = np.median(
                    [np.interp(w, x, sky[0].data[:, j]) for j in selected], axis=0
                )
                collection.append((w, f, bg, v, info))
            names.append((setup["OBJECT"][order[0]], dist[order[0]]))
    return outputs, names


def audit(frame, daily, factor, raw):
    table = pd.read_csv(ROOT / "eso_products.csv")
    assert table.science.tolist() == frame.archive_id.tolist()
    alts, names = near_background(table, raw)
    metadata = frame[["utc_day", "hmid", "corot", "archive_id"]].copy()
    print("Closest sky fibre(s):", sorted({(s, round(float(z), 3)) for s, z in names}))
    checks = []
    for n, targets in alts.items():
        row, _, _, _ = assess(metadata, targets, factor)
        checks.append({"n_nearest": n, **row})
    print(pd.DataFrame(checks).to_string(index=False))
    save(pd.DataFrame(checks), "spatial_checks.csv")
    diag = []
    for row, (w, f, bg, v, info) in zip(frame.itertuples(), raw):
        x = w / factor
        y = f - bg
        mask = (abs((x / LITHIUM - 1) * C) < 65) & v
        continuum = (x >= 6699) & (x <= 6704) & v
        max_id = np.flatnonzero(mask)[np.argmax(y[mask])]
        ratio = y[max_id] / np.median(y[continuum])
        diag.append(
            {
                "utc_day": row.utc_day,
                "archive_id": row.archive_id,
                "max_li_pixel_ratio": ratio,
                "li_max_A": x[max_id],
            }
        )
    save(pd.DataFrame(diag), "li_audit.csv")
    print("Largest narrow excursions in lithium window")
    print(pd.DataFrame(diag).nlargest(4, "max_li_pixel_ratio").to_string(index=False))
    print("Median all dates", daily.median().to_dict())
    print("Other nights median", daily[daily.utc_day != FOCUS].median().to_dict())


if __name__ == "__main__":
    profiles, frame, daily, factor, raw, clock, phot = analyze()
    audit(frame, daily, factor, raw)
