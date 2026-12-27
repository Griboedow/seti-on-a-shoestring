"""Find exactly one outlying dip, one-sided controls and the brightest control opportunities."""

import numpy as np
from archive import read, write

ID = "source_id"
BANDS = ["g", "bp", "rp"]


def classify(t):
    x = t[
        (t.g_n_obs >= 7) & (t.g_flux > 0) & np.isfinite(t.g_obs_time) & np.isfinite(t.g_flux)
    ].copy()
    f = x[["af" + str(j) for j in range(1, 10)]].to_numpy(dtype=int, copy=True)
    f[((x.transit_id.to_numpy() >> 12) & 7) == 4, -1] = 0
    x["n_reject"] = ((f & 128) != 0).sum(axis=1)
    x["af_extra"] = ((f & ~128) != 0).any(axis=1)
    x["trim"] = (x.transit_acq_flags & 4111) != 0
    x["color_issues"] = (
        (x.bp_flag | x.rp_flag) & (8192 + 16384 + 1 + 2 + 4 + 8 + 16 + 32 + 64 + 256)
    ) != 0
    x["proc_issue"] = (x.transit_proc_flags & 4096) != 0
    for b in BANDS:
        y = x[b + "_flux"].where(x[b + "_flux"].gt(0) & np.isfinite(x[b + "_flux"]))
        g = y.groupby(x.source_id)
        x[b + "_n"] = g.transform("count")
        med = g.transform("median")
        x[b + "_loss"] = 1 - y / med
    x["scatter"] = 1.4826 * x.g_loss.abs().groupby(x.source_id).transform("median")
    x["enough"] = (x.g_n >= 25) & (x.bp_n >= 15) & (x.rp_n >= 15)
    x["clipped"] = x.n_reject >= 7
    for side, sign in [("dip", 1), ("rise", -1)]:
        hit = sign * x.g_loss >= np.maximum(0.02, 6 * x.scatter)
        x[side + "_n"] = hit.groupby(x.source_id).transform("sum")
        x[side] = x.enough & x.clipped & hit & (x[side + "_n"] == 1)
        level = np.maximum(0.005, 0.25 * sign * x.g_loss)
        x[side + "_both"] = (sign * x.bp_loss >= level) & (sign * x.rp_loss >= level)
    x["test"] = x.dip & x.dip_both
    x["weak"] = x.enough & x.clipped & (x.g_loss >= 0.005)
    return x


def tables(t, s):
    x = classify(t)
    v = (
        x.loc[x.weak]
        .sort_values(["g_loss", "transit_id"], ascending=[False, True])
        .drop_duplicates(ID)
    )
    x["control"] = ~x.dip & x.transit_id.isin(v.transit_id)
    cols = ["g_n", "bp_n", "rp_n", "scatter", "enough", "dip_n", "rise_n"]
    sums = ["clipped", "dip", "rise", "test", "control"]
    a = x.groupby(ID).agg({**{c: "first" for c in cols}, **{c: "sum" for c in sums}}).reset_index()
    a = s[[ID, "cell", "group", "rank", "phot_variable_flag"]].merge(
        a, on=ID, how="left", validate="1:1"
    )
    cols = [
        ID,
        "transit_id",
        "g_obs_time",
        "n_reject",
        "af_extra",
        "trim",
        "color_issues",
        "proc_issue",
        "g_loss",
        "bp_loss",
        "rp_loss",
        "scatter",
        "dip",
        "dip_both",
        "rise",
        "rise_both",
        "test",
        "control",
    ]
    b = (
        x.loc[x.dip | x.rise | x.control, cols]
        .sort_values([ID, "transit_id"])
        .merge(
            s[
                [
                    ID,
                    "cell",
                    "group",
                    "phot_variable_flag",
                    "ra",
                    "dec",
                    "ref_epoch",
                    "pmra",
                    "pmdec",
                    "phot_g_mean_mag",
                    "phot_rp_mean_mag",
                    "bp_rp",
                ]
            ],
            on=ID,
            how="left",
            validate="m:1",
        )
    )
    return a, b


def main():
    a, b = tables(read("epochs.csv.gz"), read("sample.csv.gz"))
    print(
        a.groupby("phot_variable_flag")[
            ["enough", "clipped", "dip", "rise", "test", "control"]
        ].sum()
    )
    write(a, "counts.csv")
    write(b, "triggers.csv")


if __name__ == "__main__":
    main()
