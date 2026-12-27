"""Offline cross-checks of the common field, per-CCD and TESS comparisons."""

from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent


def read(w, k):
    return pd.read_csv(w / k)


def fields(w, d):
    v = read(w, "references.csv.gz")
    counts = read(w, "field.csv")
    saved = read(w, "simultaneous.csv")
    assert set(counts.source_id) == set(d.source_id)
    assert not v.duplicated(["target", "source_id", "transit_id"]).any()
    assert not set(v.source_id) & set(read(HERE.parent / "gaia", "sample.csv.gz").source_id)
    assert not set(v.source_id) & set(read(HERE, "events.csv.gz").source_id)
    for r in d.itertuples():
        x = v[v.target == r.source_id]
        assert (x.g_n_obs >= 7).all() and (x.g_flux > 0).all()
        found = []
        for sid, g in x.groupby("source_id"):
            if len(g) < 25:
                continue
            base = np.median(g.g_flux)
            depth = 1 - g.g_flux.to_numpy() / base
            scale = np.median(abs(depth))
            if not (2500 <= base <= 1800000 and scale < 0.01):
                continue
            for i, t in enumerate(g.transit_id):
                if (t // 4096) % 32 != (r.transit_id // 4096) % 32:
                    continue
                dt = (t // 131072 - r.transit_id // 131072) * 204800 / 1e9
                if abs(dt) <= 60:
                    found.append((sid, t, dt, depth[i], 1.4826 * scale))
        a = pd.DataFrame(
            found, columns=["source_id", "transit_id", "seconds", "loss", "scatter"]
        ).sort_values("source_id")
        b = saved[saved.target == r.source_id].sort_values("source_id")
        for k in a:
            if k.endswith("id"):
                assert a[k].tolist() == b[k].tolist()
            else:
                np.testing.assert_allclose(a[k], b[k], atol=1.0e-10)
        for radius in (15, 60):
            q = a[a.seconds.abs() <= radius]
            c = counts[(counts.source_id == r.source_id) & (counts.seconds == radius)].iloc[0]
            cut = np.maximum(0.05, 5 * q.scatter)
            assert c.n == len(q) and c.underpowered == (len(q) < 10)
            assert c.dips == (q.loss >= cut).sum() and c.rises == (-q.loss >= cut).sum()
            assert c.shared == (c.dips >= 2 or (len(q) >= 10 and q.loss.median() > 0.01))
            assert c.bright == (c.rises >= 2 or (len(q) >= 10 and q.loss.median() < -0.01))
            np.testing.assert_allclose(c["median"], q.loss.median(), atol=1e-10, equal_nan=True)
    print(w.name, "checked", len(saved), "Gaia field measurements")


def detector(w, d):
    v = read(w, "series.csv.gz")
    saved = read(w, "detector.csv").set_index("source_id")
    assert set(v.source_id) == set(saved.index) == set(d.source_id)
    assert not v.duplicated(["source_id", "transit_id"]).any()
    for r in d.itertuples():
        s = saved.loc[r.source_id]
        events = {}
        reference = []
        for q in v[v.source_id == r.source_id].itertuples():

            def col(key, q=q):
                return np.array([getattr(q, key + str(j)) for j in range(1, 10)])

            t, f, e, proc, acq = map(
                col,
                ["af_obs_time", "af_flux", "af_flux_error", "phot_ccd_proc_flags", "ccd_acq_flags"],
            )
            valid = (f > 0) & (e > 0) & np.isfinite(t + f + e)
            ok = valid & np.isin(acq, [0, 64]) & np.isin(proc, [0, 128])
            if q.transit_id == r.transit_id:
                assert (
                    s.usable == ok.sum()
                    and s.valid == valid.sum()
                    and s.mean_reject == sum(ok & (proc == 128))
                )
                assert np.nanmin(abs(t - r.g_obs_time)) < 45 / 86400
            if ok.sum() >= 6 and not np.any(abs(t - r.g_obs_time) <= 1):
                reference.append((q.transit_id, np.median(f[ok])))
            events[q.transit_id] = (t, f, e, ok, proc)
        assert s.nbase == len(reference)
        if s.nbase < 15:
            continue
        samples = np.array([b for j, b in reference])
        base = np.median(samples)
        low = base - 3 * 1.4826 * np.median(abs(samples - base))
        np.testing.assert_allclose([s.low, s.baseline], [low, base])

        def estimate(key, strict=False, factor=1, events=events, r=r, low=low):
            t, f, e, ok, proc = events[key]
            bounds = []
            for j in range(3):
                cols = np.arange(j, j + 7)
                if not all(ok[cols]) or (strict and proc[cols].any()):
                    continue
                if np.any(np.abs(np.diff(t[cols]) * 86400 - 4.86) > 0.15):
                    continue
                bounds.append(
                    min([r.g_loss] + [1 - (factor * f[k] + 2 * e[k]) / low for k in cols])
                )
            return max(bounds, default=np.nan)

        np.testing.assert_allclose(
            [s.floor, s.strict],
            [estimate(r.transit_id), estimate(r.transit_id, True)],
            atol=1e-9,
            equal_nan=True,
        )
        a = np.array([estimate(k) for k, _ in reference])
        b = np.array([estimate(k, factor=1 - r.g_loss) for k, _ in reference])
        assert s.eligible == np.isfinite(a).sum() and s.false_hits == sum(a > 0)
        assert s.injected == sum(b > 0) and s.added == sum((b > 0) & ~(a > 0))
    print(w.name, "checked", len(v), "per-CCD transits")


def main():
    for w in [HERE, HERE.parent / "gaia", HERE.parent / "january"]:
        d = read(w, "ranked.csv")
        if (w / "field.csv").exists():
            fields(w, d)
        if (w / "detector.csv").exists():
            detector(w, d)


if __name__ == "__main__":
    main()
