"""Fixed-duration scan of the actual bins and injection trials."""

from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
WIDTHS = (8, 12, 16, 24)
SIGN = {"fade": 1, "rise": -1}
T0 = 2770
NBIN = 105


def load():
    stars = pd.read_csv(HERE / "stars.csv.gz").set_index("tic")
    bins = pd.read_csv(HERE / "bins.csv.gz")
    return stars, bins


def grids(stars, bins):
    grid = pd.Index(np.arange(NBIN) + 4 * T0)
    assert bins.quarter.isin(grid).all()
    for group, mask in [
        ("primary", stars.crowding >= 0.75),
        ("blend", stars.crowding.between(0.25, 0.75, inclusive="left")),
    ]:
        st = stars[mask]
        x = np.stack(
            [
                bins.pivot(index="tic", columns="quarter", values=k)
                .reindex(index=st.index, columns=grid)
                .to_numpy()
                for k in ("sap", "pdc")
            ],
            axis=-1,
        )
        crowd = st.crowding.to_numpy()
        correction = np.ones((len(st), 2))
        if group == "blend":
            correction[:, 0] = crowd
        yield group, st.index.to_numpy(), crowd, correction, x


def locations(x, width):
    ok = np.isfinite(x[:, :, 0])
    pad = np.pad(ok, ((0, 0), (14, 14))).astype(int)
    c = np.pad(np.cumsum(pad, axis=1), ((0, 0), (1, 0)))
    s = np.arange(NBIN - width + 1) + 14
    full = c[:, s + width] - c[:, s] == width
    left = c[:, s - 2] - c[:, s - 14] >= 8
    right = c[:, s + width + 14] - c[:, s + width + 2] >= 8
    return np.nonzero(full & left & right)


def score(x, scale, i, s, w, edge=0):
    # The exterior NaNs permit partial references at the edges but never an incomplete event.
    f = np.pad(x, ((0, 0), (14, 14), (0, 0)), constant_values=np.nan)
    l = f[i[:, None], s[:, None] + np.arange(12)]
    r = f[i[:, None], s[:, None] + w + 16 + np.arange(12)]
    y = x[i[:, None], s[:, None] + np.arange(w)]
    ref = np.concatenate((l, r), axis=1)
    base = np.nanmedian(ref, axis=1)
    norm = base * scale[i]
    noise = np.maximum(0.005, 1.4826 * np.nanmedian(abs(ref - base[:, None, :]), axis=1) / norm)
    step = abs(np.nanmedian(l, axis=1) - np.nanmedian(r, axis=1)) / norm
    loss = (base[:, None, :] - y) / norm[:, None, :]
    dep = np.median(loss, axis=1)
    results = {}
    for sign, pol in SIGN.items():
        low = loss * pol >= 0.03
        hit = (
            (step <= 0.03)
            & (dep * pol >= np.maximum(0.07, 5 * noise))
            & low[:, edge]
            & low[:, -1 - edge]
            & (low.sum(1) * 4 >= 3 * w)
        )
        results[sign] = hit
    return results, dep, noise, step


def actual(stars, bins):
    rows = []
    availability = []
    for group, tic, crowd, scale, x in grids(stars, bins):
        for w in WIDTHS:
            i, s = locations(x, w)
            availability.append(
                pd.DataFrame(
                    {
                        "group": group,
                        "tic": tic,
                        "width": w / 4,
                        "opportunities": np.bincount(i, minlength=len(tic)),
                    }
                )
            )
            if not len(i):
                continue
            h, d, n, step = score(x, scale, i, s, w)
            for sign, hit in h.items():
                k = hit.any(1)
                dep = d[k] * SIGN[sign]
                rows.append(
                    pd.DataFrame(
                        {
                            "group": group,
                            "tic": tic[i[k]],
                            "sign": sign,
                            "start": T0 + s[k] / 4,
                            "width": w / 4,
                            "sap": hit[k, 0],
                            "pdc": hit[k, 1],
                            "sap_depth": dep[:, 0],
                            "pdc_depth": dep[:, 1],
                            "sap_noise": n[k, 0],
                            "pdc_noise": n[k, 1],
                            "sap_step": step[k, 0],
                            "pdc_step": step[k, 1],
                        }
                    )
                )
    windows = pd.concat(rows, ignore_index=True)
    order = windows[windows.sap].sort_values(
        ["sap_depth", "width", "start", "tic"], ascending=[False, False, True, True]
    )
    pred = (
        order.drop_duplicates(["tic", "sign"])
        .groupby(["group", "sign"])
        .head(40)
        .reset_index(drop=True)
    )
    return {
        "coverage": pd.concat(availability, ignore_index=True),
        "windows": windows,
        "continuous": pred,
    }


def profile(center, duration):
    # Exact trapezoid area in each nominal six-hour bin.
    t = np.arange(NBIN + 1) - center
    u = duration / 4

    def integral(z):
        ramp = np.clip(z, 0, u)
        return ramp**2 / (2 * u) + np.maximum(0, z - u)

    return np.diff(integral(t + 2 * u) - integral(t - u))


def power(stars, bins):
    rows = []
    for group, tic, crowd, scale, x in grids(stars, bins):
        where = {w: locations(x, w) for w in WIDTHS}
        for center in (24, 52):
            cases = []
            supported = np.zeros(len(tic), bool)
            for w, (i, s) in where.items():
                k = abs(s + w / 2 - center) <= 2
                if k.any():
                    cases.append((i[k], s[k], w))
                    supported[i[k]] = True
            for duration, depth in [(0, 0.0)] + [
                (w, d) for w in WIDTHS for d in (0.1, 0.2, -0.1, -0.2)
            ]:
                injected = x
                if depth and cases:
                    p = profile(center, duration)
                    assert np.isclose(p.sum(), duration * 0.75)
                    injected = x * (
                        1
                        - depth
                        * p[None, :, None]
                        * np.column_stack([crowd, np.ones(len(tic))])[:, None, :]
                    )
                out = np.zeros((len(tic), 3), bool)
                for i, s, w in cases:
                    hits, *_ = score(injected, scale, i, s, w)
                    h = hits["fade" if depth >= 0 else "rise"]
                    out[i[h[:, 0]], 0] = True
                    out[i[h[:, 1]], 1] = True
                    out[i[h.all(1)], 2] = True
                rows.append(
                    {
                        "group": group,
                        "center": T0 + center / 4,
                        "days": duration / 4,
                        "depth": depth,
                        "n": len(tic),
                        "supported": int(supported.sum()),
                        "sap": int(out[:, 0].sum()),
                        "pdc": int(out[:, 1].sum()),
                        "same_window": int(out[:, 2].sum()),
                    }
                )
    return pd.DataFrame(rows)


if __name__ == "__main__":
    data = load()
    for key, table in actual(*data).items():
        print(key, table.shape, flush=True)
        if key == "continuous":
            print(table.head(12).to_string(index=False), flush=True)
        table.to_csv(HERE / f"{key}.csv", index=False)
    trials = power(*data)
    trials.to_csv(HERE / "injections.csv", index=False)
    print(trials[trials.depth == 0.2].to_string(index=False))
