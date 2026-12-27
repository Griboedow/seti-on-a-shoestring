"""Look on both sides of the break, with the missing interval reserved for ZTF."""

import numpy as np
import pandas as pd
from scan import HERE, SIGN, T0, WIDTHS, grids, load, profile

LEFT = 49
RIGHT = 54
MID = (LEFT + RIGHT) * 0.5


def measure(x, scale, shift, side):
    lo = LEFT + 4 * shift
    hi = RIGHT + 4 * shift
    inside = x[:, [lo - 2, lo - 1, hi, hi + 1] if side == 2 else [lo - 1, hi]]
    # Whole bins outside the 3 d exclusion radius, with 1/8 d rounding.
    l = x[:, max(0, lo - 22) : lo - 10]
    r = x[:, hi + 10 : hi + 22]
    assert min(l.shape[1], r.shape[1]) >= 8
    ok = (
        np.isfinite(inside[:, :, 0]).all(1)
        & (np.isfinite(l[:, :, 0]).sum(1) >= 8)
        & (np.isfinite(r[:, :, 0]).sum(1) >= 8)
    )
    l, r = l[ok], r[ok]
    ref = np.concatenate([l, r], axis=1)
    base = np.nanmedian(ref, axis=1)
    norm = base * scale[ok]
    step = abs(np.nanmedian(l, axis=1) - np.nanmedian(r, axis=1)) / norm
    noise = np.maximum(0.005, 1.4826 * np.nanmedian(abs(ref - base[:, None, :]), axis=1) / norm)
    y = (base[:, None, :] - inside[ok]) / norm[:, None, :]
    dep = np.median(y, axis=1)
    for sign, pol in SIGN.items():
        hit = (
            (step <= 0.03)
            & (dep * pol >= np.maximum(0.07, 5 * noise))
            & np.all(y * pol >= 0.03, axis=1)
        )
        yield ok, sign, hit, dep * pol


def run(stars, bins):
    rows = []
    signals = []
    controls = []
    for group, tic, crowd, scale, x in grids(stars, bins):
        for side in [2, 1]:
            for shift in [0, -7, -6, -5, -4, 4, 5, 6, 7]:
                for ok, sign, hit, dep in measure(x, scale, shift, side):
                    common = hit.all(1)
                    controls.append(
                        {
                            "side": side,
                            "group": group,
                            "shift": shift,
                            "sign": sign,
                            "n": len(tic),
                            "usable": int(ok.sum()),
                            "sap": int(hit[:, 0].sum()),
                            "pdc": int(hit[:, 1].sum()),
                            "both": int(common.sum()),
                        }
                    )
                    for t, d in zip(tic[ok][common], dep[common]):
                        signals.append(
                            {
                                "side": side,
                                "group": group,
                                "tic": t,
                                "sign": sign,
                                "shift": shift,
                                "start": T0 + LEFT / 4 + shift,
                                "width": (RIGHT - LEFT) / 4,
                                "sap_depth": d[0],
                                "pdc_depth": d[1],
                            }
                        )
            for w in WIDTHS:
                p = profile(MID, w)
                for amplitude in (0.1, 0.2, -0.1, -0.2):
                    new = x * (
                        1
                        - amplitude
                        * p[None, :, None]
                        * np.column_stack([crowd, np.ones(len(tic))])[:, None, :]
                    )
                    for ok, sign, hit, dep in measure(new, scale, 0, side):
                        if SIGN[sign] * amplitude < 0:
                            continue
                        rows.append(
                            {
                                "side": side,
                                "group": group,
                                "days": w / 4,
                                "depth": amplitude,
                                "n": len(tic),
                                "usable": int(ok.sum()),
                                "sap": int(hit[:, 0].sum()),
                                "pdc": int(hit[:, 1].sum()),
                                "both": int(hit.all(1).sum()),
                            }
                        )
    return {
        "edges": pd.DataFrame(controls),
        "edge_events": pd.DataFrame(
            signals,
            columns=[
                "side",
                "group",
                "tic",
                "sign",
                "shift",
                "start",
                "width",
                "sap_depth",
                "pdc_depth",
            ],
        ),
        "edge_power": pd.DataFrame(rows),
    }


if __name__ == "__main__":
    for name, d in run(*load()).items():
        d.to_csv(HERE / f"{name}.csv", index=False)
        if name == "edges":
            print(d[d["shift"] == 0].to_string(index=False))
        elif name == "edge_power":
            print(d[d.depth == 0.2].to_string(index=False))
        else:
            print(d.to_string(index=False))
