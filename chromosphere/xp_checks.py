"""Post-lock diagnostic of calibration sensitivity, including a different star."""

import numpy as np
import pandas as pd

from flare import EVENT, NEIGHBOR, robust
from sources import SOURCE_ID
from xp import W0, assess, extract, models, observations


def displaced(table, mean, du):
    """Shift the incident mean in pseudo-wavelength before instrument convolution."""
    from gaiaxpy.xp_epoch_spectra import evaluate_design

    moved = table[["bp_pwl_neighbour", "rp_pwl_neighbour"]].copy()
    moved["rp_pwl_neighbour"] = [
        u + du if u is not None else None for u in moved.rp_pwl_neighbour
    ]
    design = evaluate_design(moved, disable_info=True)
    return {
        int(i): a @ d @ mean
        for i, a, d in zip(table.transit_id, table.rp_a_ij, design.rp_design)
        if a is not None
    }


def checks(sid, flat, lines):
    primary = sid == SOURCE_ID
    elig = pd.read_csv("photometry.csv" if primary else "neighbor.csv").set_index(
        "transit_id"
    )
    mean, table = observations(sid)
    test = [-0.2, -0.05, 0.05, 0.2]
    models_at = {du: displaced(table, mean, du) for du in test}
    rows = []
    for row in table.itertuples(index=False):
        ident = int(row.transit_id)
        if row.rp_a_ij is None or not elig.loc[ident, "eligible"]:
            continue
        baseline, _ = extract(row, mean, flat, lines, 1)
        if baseline is None:
            continue
        gradient = (models_at[0.05][ident] - models_at[-0.05][ident]) / 0.1
        refined, _ = extract(row, mean, flat, lines, 1, derivative=gradient)
        rec = {
            "transit_id": ident,
            "bjd_tdb": elig.loc[ident, "bjd_tdb"],
            "initial_nm": baseline["width_nm"],
            "width_nm": refined["width_nm"],
            "derivative_bins": refined["center_shift_bins"],
            "nominal_chi2_dof": baseline["chi2_dof"],
            "alternative_chi2_dof": refined["chi2_dof"],
        }
        for du, key in [(-0.2, "blue"), (0.2, "red")]:
            for deriv, model_key in [(None, "sample"), (gradient, "incident")]:
                bias, _ = extract(
                    row,
                    mean,
                    flat,
                    lines,
                    1,
                    derivative=deriv,
                    synthetic=models_at[du][ident],
                )
                rec[f"{key}_{model_key}_bias_nm"] = bias["width_nm"]
        rows.append(rec)
    df = pd.DataFrame(rows).sort_values("bjd_tdb")
    print("Source", sid, len(df))
    print("Median absolute false widths in nm for 0.2 pseudo-wavelength shifts")
    print(df.filter(like="bias_nm").abs().median().round(4).to_string())
    if primary:
        alt = assess(df.copy())
        out = alt[alt.transit_id == EVENT]
        print("Alternative derivative", out.round(5).to_string(index=False))
        nominal = pd.read_csv("xp_lines.csv")
        nominal = nominal[nominal.line_nm == W0]
        print(
            "Nominal Pearson correlation shift / phase residual",
            nominal.center_shift_bins.corr(nominal.residual_nm),
        )
        print("Median nominal chi2/dof", nominal.chi2_dof.median())
        assert np.allclose(nominal.width_nm, df.initial_nm)
    return df


def main():
    flat, lines = models()
    x = checks(SOURCE_ID, flat, lines)
    y = checks(NEIGHBOR, flat, lines)
    z, _, spread = robust(y.initial_nm.to_numpy())
    print("Neighbor robust scatter in nm", spread)
    y["initial_z"] = z
    both = pd.merge_asof(
        x,
        y.rename(columns={"bjd_tdb": "near_bjd_tdb"}),
        left_on="bjd_tdb",
        right_on="near_bjd_tdb",
        direction="nearest",
        suffixes=("", "_near"),
        tolerance=120.0 / 86400.0,
    )
    good = both.initial_nm_near.notna()
    event = both[both.transit_id == EVENT]
    print("Matched", good.sum(), "Pearson", both.initial_nm.corr(both.initial_nm_near))
    print(
        "Comparison at event",
        event[["initial_nm_near", "initial_z"]].round(5).to_string(index=False),
    )
    out = both.drop(columns=["transit_id_near"])
    out.to_csv("xp_stress.csv", index=False, float_format="%.11f")


if __name__ == "__main__":
    main()
