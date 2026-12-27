"""Offline cross-checks from saved nightly rows, six-hour bins and stacks."""

import hashlib
from itertools import combinations
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent


def read(name):
    return pd.read_csv(ROOT / f"{name}.csv")


def ground(prefix):
    counts = read(prefix + "coverage")
    a = counts.sum()
    assert len(counts) == 21 and a.objects == 704512 and a.supported == 1117710
    assert (counts.supported <= counts.enough).all() and (
        counts.enough <= counts.in_sector
    ).all()
    assert (a.tested_oids, a.nights, a.bracketed) == (
        (8017, 994444, 57423) if prefix else (9875, 1034078, 971585)
    )
    signals = read(prefix + "signals")
    nominations = read(prefix + "nominations")
    nights = read(prefix + "nights")
    assert (
        (nights.nref >= 5).all()
        and (abs(nights["median"] - 1) <= 0.04).all()
        and (nights.mad <= 0.04).all()
    )
    for r in signals.itertuples(index=False):
        frame = nights[(nights.oid == r.oid) & (nights.sector == r.sector)].set_index(
            "hmjd"
        )
        x = frame.loc[[r.t1, r.t2]]
        sign = 1 if r.kind == "dip" else -1
        depth = sign * (1 - x.flux)
        np.testing.assert_allclose(depth, [r.depth1, r.depth2], atol=1e-7)
        np.testing.assert_allclose((depth / x.error).min(), r.z, rtol=2e-6)
        assert 0.75 <= r.t2 - r.t1 <= 1.75 if prefix else 2 <= r.t2 - r.t1 <= 7
        stable = frame.index[abs(frame.flux - 1) <= 0.06]
        assert any((r.t1 - stable > 0) & (r.t1 - stable <= 20)) and any(
            (stable - r.t2 > 0) & (stable - r.t2 <= 20)
        )
        inside = frame.flux[(frame.index > r.t1) & (frame.index < r.t2)]
        broken = any(sign * (1 - inside) < 0.05)
        assert r.broken == broken and r.primary == (
            not broken and r.z >= 3 and depth.min() >= 0.08
        )
    for label in ("dip", "rise"):
        subset = signals[signals.kind == label]
        assert (
            len(subset[subset.primary]) == a[label]
            and len(subset[subset.primary | subset.broken]) == a[label + "_raw"]
        )
    assert (a.dip, a.dip_raw, a.rise) == ((1, 1, 0) if prefix else (0, 5, 2))
    for n in nominations.itertuples(index=False):
        cand = signals[
            (signals.oid == n.oid) & (~signals.broken) & (signals.kind == "dip")
        ]
        assert cand.z.max() == n.z
        for t, b in ((n.t1, n.btjd1), (n.t2, n.btjd2)):
            assert 58 < 86400 * (b + 56999.5 - t) < 80
    sim = read(prefix + "recovery")
    assert (sim.loss10 <= sim.loss20).all() and (sim.loss20 <= sim.bracketed).all()
    assert (sim.bracketed <= sim.paired).all() and (sim.paired <= sim.measured).all()
    d = sim.groupby("hours").sum()
    assert (d.trials == a.included * 19 * 8).all() and (
        d.measured == a.seasons * 8
    ).all()
    assert list(d.loss10) == ([18866, 24945, 30006] if prefix else [0, 59235, 253146])
    return nominations


def score(n, d, offset=0, insert=0):
    def get(label, a, b):
        subset = d[
            (d.grid == label) & (d.k >= a + offset) & (d.k < b + offset) & (d.n >= 54)
        ]
        return subset.flux.to_numpy(), subset.err.to_numpy()

    left, el = get("left", -20, -4)
    right, er = get("right", 4, 20)
    core, ec = get("middle", -4, 4)
    counts = (len(left), len(right), len(core))
    if min(counts[:2]) < 4 or counts[2] < 6:
        return counts, False, False, None
    base = (np.median(left) + np.median(right)) / 2
    if base <= 0:
        return counts, False, False, None
    flank = np.r_[left, right]
    sigma = max(
        np.median(np.r_[el, er, ec]), 1.4826 * np.median(abs(flank - np.median(flank)))
    )
    se = sigma * np.sqrt(
        np.pi / 2 * (0.25 / counts[0] + 0.25 / counts[1] + 1 / counts[2])
    )
    values = 1 - core * (1 - insert) / base
    loss = np.median(values)
    z = base * loss / se
    expected = insert or min(n.depth1, n.depth2)
    hit = (
        loss >= expected * 0.4
        and z >= 5
        and sum(values >= expected * 0.25) >= 6
        and all(values > 0.01)
    )
    return counts, True, hit, (base, loss, z, sum(values <= 0.01))


def edge_check(n, bins):
    record = n.loc[7]
    with np.load(ROOT / "position.npz") as data:
        stamps = data["stamps"]
    for row, (before, core, after) in zip(
        read("position").itertuples(index=False), stamps, strict=True
    ):
        diff = (before + after) / 2 - core
        y, x = np.indices(diff.shape)
        weight = np.where(diff >= 0.5 * np.nanmax(diff), diff, 0)
        offset = np.hypot(
            np.average(x, weights=weight) - row.x, np.average(y, weights=weight) - row.y
        )
        np.testing.assert_allclose(offset, row.centroid_offset, atol=2e-6)
    summary = read("edge")
    samples = read("samples")
    for visit in read("visits").itertuples(index=False):
        obs = samples[(samples.visit == visit.visit) & (samples.ap == visit.ap)]
        base = summary[summary.ap == visit.ap].baseline.iloc[0]
        assert len(obs) == visit.n and (abs(obs.delta_s) <= 900).all()
        if len(obs):
            np.testing.assert_allclose(abs(visit.nearest_s), abs(obs.delta_s).min())
        if len(obs) >= 5 and base > 0:
            np.testing.assert_allclose(
                visit.tess_loss, 1 - obs.flux.median() / base, atol=1e-8
            )
    raw = read("endpoints")
    for row in summary.itertuples(index=False):
        aperture = bins[(bins["rank"] == 7) & (bins.ap == row.ap) & (bins.n >= 54)]
        core = aperture[(aperture.grid == "middle") & aperture.k.between(-4, 3)]
        late = aperture[(aperture.grid == "right") & aperture.k.between(4, 43)]
        assert row.core == len(core) and row.reference == len(late)
        base = late.flux.median()
        assert row.support == (len(late) >= 24 and len(core) >= 6 and base > 0)
        if not row.support:
            continue
        sigma = max(
            1.4826 * np.median(abs(late.flux - base)),
            np.median(np.r_[late.err, core.err]),
        )
        se = sigma * np.sqrt(np.pi / 2 * (1 / row.reference + 1 / row.core))
        depth = 1 - (1 - row.insert) * core.flux / base
        loss = depth.median()
        z = loss * base / se
        np.testing.assert_allclose(
            [row.baseline, row.noise, row.loss, row.z],
            [base, sigma, loss, z],
            atol=1e-8,
        )
        target = row.insert or min(record.depth1, record.depth2)
        assert (
            row.low == (depth >= 0.25 * target).sum()
            and row.returns == (depth <= 0.01).sum()
        )
        assert row.passed == (
            z >= 5 and loss >= 0.4 * target and row.low >= 6 and not row.returns
        )
        for k, t in enumerate([record.btjd1, record.btjd2], 1):
            values = raw[(raw.ap == row.ap) & (raw.endpoint == k)]
            assert (
                len(values) == getattr(row, f"n{k}")
                and (abs(values.btjd - t) <= 15 / 1440).all()
            )
            measured = 1 - values.flux.median() / base if len(values) >= 5 else np.nan
            np.testing.assert_allclose(measured, getattr(row, f"near{k}"), atol=1e-8)


def reselect(n):
    # All star-sectors with two or more strong nights of either sign,
    # including pairs rejected by the bracket or intervening-night veto.
    summary = read("counts")
    all_nights = read("tails")
    count = 0
    key = lambda r: (r.oid, r.sector, r.t1, r.t2, r.kind, bool(r.broken))
    first = n.loc[1:6]
    for prefix in ["", "short_"]:
        low, high = (0.75, 1.75) if prefix else (2.0, 7.0)
        selected = set()
        before = 0
        count = 0
        for (oid, sector), group in all_nights.groupby(["oid", "sector"]):
            t = group.hmjd.to_numpy()
            f = group.flux.to_numpy()
            deep = np.nonzero(
                (abs(1 - f) >= 0.08) & (abs(1 - f) >= 3 * group.error.to_numpy())
            )[0]
            count += len(deep)
            assert len(deep) >= 2
            ra, dec = np.deg2rad(group[["ra", "dec"]].iloc[0].to_numpy())
            other = np.deg2rad(first.dec)
            cossep = np.sin(dec) * np.sin(other) + np.cos(dec) * np.cos(other) * np.cos(
                ra - np.deg2rad(first.ra)
            )
            if prefix and np.max(cossep) >= np.cos(np.deg2rad(10 / 60)):
                continue
            for i, j in combinations(deep, 2):
                if not low <= t[j] - t[i] <= high or (1 - f[i]) * (1 - f[j]) < 0:
                    continue
                before += 1
                normal = t[abs(f - 1) <= 0.06]
                if not np.any((normal < t[i]) & (normal >= t[i] - 20)):
                    continue
                if not np.any((normal > t[j]) & (normal <= t[j] + 20)):
                    continue
                sign = np.sign(1 - f[i])
                broken = np.any(sign * (1 - f[i + 1 : j]) < 0.05)
                selected.add(
                    (
                        oid,
                        sector,
                        t[i],
                        t[j],
                        "dip" if sign > 0 else "rise",
                        bool(broken),
                    )
                )
        rows = read(prefix + "signals")
        stored = {key(r) for r in rows.itertuples(index=False) if r.primary or r.broken}
        assert (
            selected == stored
            and summary.single.sum() + count == summary.dips.sum() + summary.rises.sum()
        )
        print(
            f"{low * 24:g}–{high * 24:g} hours: {before} signed pairs, {len(selected)} bracketed"
        )


def main():
    for path, sha in [
        (
            "nominations",
            "1f5adbbc3faffa7c56188045688a8d832e72a6af6a022cc15cbd9a872cb47ea7",
        ),
        (
            "short_nominations",
            "1ae2843367e48153fb9ec4f979c982d6ac75c0aac78bc98544b1537bafbf6705",
        ),
    ]:
        assert hashlib.sha256((ROOT / (path + ".csv")).read_bytes()).hexdigest() == sha
    n = pd.concat([ground(""), ground("short_")]).set_index("rank")
    reselect(n)
    peers = read("peers")
    for (rank, endpoint), d in peers.groupby(["rank", "endpoint"]):
        np.testing.assert_allclose(
            d.hmjd.median(), n.loc[rank, f"t{endpoint}"], atol=1e-7, rtol=0
        )
        np.testing.assert_allclose(
            1 - d.flux.median(), n.loc[rank, f"depth{endpoint}"], atol=1e-7
        )
    assert (
        len(peers[peers["rank"] == 7]) == 5
        and peers[peers["rank"] == 7].deeper.sum() == 0
    )
    tests = read("space")
    bins = read("bins")
    assert (bins.flux.notna() == (bins.n >= 54)).all()
    target = tests[tests.ap == 0]
    if 7 in set(target["rank"]) and target[target["rank"] == 7].left.iloc[0] < 4:
        edge_check(n, bins)
    assert set(target["rank"]) == set(read("registry")["rank"])
    for row in tests.itertuples(index=False):
        d = bins[(bins["rank"] == row.rank) & (bins.ap == row.ap)]
        counts, ok, hit, details = score(n.loc[row.rank], d)
        assert (
            counts == (row.left, row.right, row.core)
            and ok == row.support
            and row.passed == hit
        )
        if ok:
            np.testing.assert_allclose(
                details, [row.baseline, row.loss, row.z, row.returns], atol=1e-8
            )
    for r in read("translations").itertuples(index=False):
        d = bins[(bins["rank"] == r.rank) & (bins.ap == 0)]
        result = [
            score(n.loc[r.rank], d, k, r.insert) for k in range(r.first, r.last + 1)
        ]
        assert (
            len(result) == r.tried
            and sum(z[1] for z in result) == r.supported
            and sum(z[2] for z in result) == r.passed
        )
    with np.load(ROOT / "stacks.npz") as data:
        assert list(data["rank"]) == list(target["rank"])
        for pair, row in zip(data["images"], target.itertuples(index=False)):
            if not row.support:
                continue
            image = pair[1]
            y, x = np.indices(image.shape)
            weight = np.where(image >= np.nanmax(image) / 2, image, 0).clip(0)
            np.testing.assert_allclose(
                [np.average(u, weights=weight) for u in (x, y)],
                [row.x + row.dx, row.y + row.dy],
                atol=1e-5,
            )
    print(
        f"Passed ground pair and injection checks. Replayed {len(tests)} apertures, {target.support.sum()} supported target windows and {target.passed.sum()} temporal hits."
    )


if __name__ == "__main__":
    main()
