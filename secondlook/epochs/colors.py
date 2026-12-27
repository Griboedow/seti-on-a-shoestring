"""Secondary test on reserved stars and descriptive recovery conditional on losses."""

from measure import HERE, ID, WIDTH, deviation, np, pd, prepare, write


def timing(t):
    reserved = pd.read_csv(HERE / "reserved.csv")
    ids = pd.read_csv(HERE / "contrasts.csv")
    subset = t[t.source_id.isin(reserved.source_id) & t.source_id.isin(ids.source_id)]
    classes = ["rejected", "accepted", "prefilter", "mixed"]
    rng = np.random.default_rng(2819)
    n = 4096
    counts = np.zeros((len(classes), n + 1), dtype=int)
    stars = np.zeros(len(classes), dtype=int)
    for i, g in subset.groupby(ID):
        offsets = np.r_[0.0, rng.random(n)]
        for j, key in enumerate(classes):
            phase = g.loc[g.confirm & (g.state == key), "phi3"].values
            if len(phase) == 0:
                continue
            stars[j] += 1
            counts[j] += (deviation(phase[:, None] + offsets) <= WIDTH).any(axis=0)
    rows = []
    for label, totals, num in zip(classes, counts, stars):
        observed = totals[0]
        null = totals[1:]
        rows.append(
            {
                "state": label,
                "reserved": len(reserved),
                "eligible": subset.source_id.nunique(),
                "any_phase": num,
                "primary": observed,
                "rotated_mean": null.mean(),
                "rotated99": np.quantile(null, 0.99),
                "rotated_ge": (null >= observed).sum(),
                "draws": n,
            }
        )
    out = pd.DataFrame(rows)
    write(out, "colors.csv")
    print(out.to_string(index=False))


def conditional():
    stars = pd.read_csv(HERE / "losses.csv")
    power = pd.read_csv(HERE / "trials.csv.gz")
    t = power[power.source_id.isin(stars.loc[stars.lost_all_flags, ID])]
    x = t.pivot(index=ID, columns=["subset", "trial"], values="detected")
    x.columns = ["_".join(v) for v in x.columns]
    out = stars[[ID, "star", "dip", "dip_rejected", "confirmed", "lost_only_128"]].merge(
        x.reset_index(), on=ID, validate="1:1"
    )
    out["trials"] = 64
    write(out, "loss_power.csv")
    print(t.groupby(["trial", "subset"])[["n", "sampled", "detected"]].sum())


if __name__ == "__main__":
    timing(prepare())
    conditional()
