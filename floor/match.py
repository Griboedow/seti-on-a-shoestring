"""Compare calibrated W2 scans at the same orbital phases across missions."""
from measure import ROOT, data, np, pd, save


def assign(scans):
    fits = pd.read_csv(ROOT / "fits.csv")
    epochs = fits.query("star == 0").sort_values("visit")
    assert np.array_equal(epochs.visit, np.arange(23))
    dt = np.abs(scans.mjd.to_numpy()[:, None] - epochs.mjd.to_numpy())
    scans = scans.assign(visit=dt.argmin(1))
    keys = ["star", "visit"]
    z = scans.merge(fits[keys + ["n"]], on=keys, validate="many_to_one")
    assert (z.groupby(keys).y.transform("size") == z.n).all()
    assert len(z) == fits.n.sum()
    return z


def compare(z, scales):
    late = z[z.visit >= 2]
    p, v, y = late.phase.to_numpy(), late.visit.to_numpy(), late.y.to_numpy()
    if not len(v):
        return
    for e in (0, 1):
        early = z[z.visit == e]
        pieces = [np.flatnonzero(v == j) for j in np.unique(v)]
        for row in early.itertuples():
            dist = np.abs((p - row.phase + .5) % 1 - .5)
            i = np.array([a[dist[a].argmin()] for a in pieces])
            i = i[dist[i] <= .025]
            assert len(i) == len(np.unique(v[i]))
            for part in (["all", "spring", "autumn"] if row.star == 0 else ["all"]):
                use = i if part == "all" else i[v[i] % 2 == int(part == "autumn")]
                later = np.median(y[use] / scales[e, v[use]]) if len(use) >= 4 else np.nan
                yield dict(star=row.star, early=e, scan_id=row.scan_id, part=part,
                           phase=row.phase, flux=row.y, count=len(use), later=later,
                           loss=row.y - later, mean=early.y.mean())


def contrast(s, width):
    p = s.phase.to_numpy()
    loss = s.loss.to_numpy()
    b = loss[(np.minimum(p, 1-p) <= width) & np.isfinite(loss)]
    f = loss[(np.abs(p-.5) <= width) & np.isfinite(loss)]
    row = dict(bright_n=len(b), faint_n=len(f))
    if min(len(b), len(f)) < 2:
        return row
    dx = b.mean() - f.mean()
    drop = [np.delete(b, j).mean() - f.mean() for j in range(len(b)) if len(b) > 2]
    drop += [b.mean() - np.delete(f, j).mean() for j in range(len(f)) if len(f) > 2]
    return dict(**row, bright=b.mean(), faint=f.mean(), difference=dx,
                fraction=dx / s["mean"].iloc[0], drop_n=len(drop),
                drop_min=min(drop, default=np.nan), drop_max=max(drop, default=np.nan))


def run():
    visits = pd.read_csv(ROOT / "visits.csv")
    scales = np.full((2, 23), np.nan)
    scales[visits.early, visits.visit] = visits.scale
    assert np.all(scales[:, 2:] > 0)
    z = assign(data())
    scans = pd.DataFrame(r for _, d in z.groupby("star") for r in compare(d, scales))
    sides = pd.DataFrame(dict(star=k, early=e, part=a, width=w, **contrast(s, w))
                         for (k, e, a), s in scans.groupby(["star", "early", "part"])
                         for w in ([.125, .10, .15] if k == 0 else [.125]))
    primary = sides.query("part == 'all' and width == .125")
    scores = primary.pivot(index="star", columns="early", values="fraction")
    scores["smaller"] = scores.min(axis=1, skipna=False)
    scores = scores.sort_values("smaller", ascending=False).reset_index()
    target = sides.query("star == 0")
    save(scans.query("star == 0"), "matched_scans.csv")
    save(target, "matched_sides.csv")
    save(scores.rename(columns={0: "march", 1: "september"}), "matched_controls.csv")
    print(target.round(5).to_string(index=False))
    print(scores.smaller.count(), scores.head().to_string(index=False))


if __name__ == "__main__":
    run()
