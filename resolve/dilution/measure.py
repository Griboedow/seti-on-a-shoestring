"""Reassign nested W2 veto labels, keeping measurements and errors in place."""
from pathlib import Path
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent
N = 8192
PHASE = pd.read_csv(ROOT.parents[1]/"epoch/fits.csv").query(
    "mode=='joint' and band=='rv' and not elliptic").combined_W2.item()


def masks(data, method, rng):
    # Labels 0,1,2 encode clean, bad in the annulus, bad in the core.
    assert not (data.r15 & ~data.r20).any()
    label = data.r15.astype(int) + data.r20.astype(int)
    out = np.empty((N+1, len(data)), dtype=np.int8)
    out[0] = label
    for _, g in data.groupby("visit"):
        j = g.index.to_numpy()
        if method == "rotate":
            idx = (np.arange(len(j)) + rng.integers(len(j), size=(N, 1))) % len(j)
            out[1:, j] = out[0, j][idx]
        else:
            out[1:, j] = rng.permuted(np.broadcast_to(out[0, j], (N, len(j))), axis=1)
        for level in (1, 2):
            assert np.all((out[:, j] >= level).sum(1) == (out[0, j] >= level).sum())
    return out


def harmonic(data):
    t = 2*np.pi*(data.phase.to_numpy() - PHASE)
    return np.column_stack((np.cos(t), np.sin(t), np.cos(2*t), np.sin(2*t)))


def fit(data, flux, keep, weighted):
    """Eliminate visit constants via weighted within-visit cross-products."""
    lhs = np.zeros((len(keep), 4, 4))
    rhs = np.zeros((len(keep), 4))
    design = harmonic(data)
    for _, g in data.groupby("visit"):
        j = g.index.to_numpy()
        x, y = design[j], flux[j]
        w = keep[:, j] * (g.w.to_numpy() if weighted else 1.)
        den = w.sum(1, keepdims=True)
        if den[0] <= 1e-12:
            continue
        mu = (w @ y[:, None]) / den
        sx = w @ x
        gram = (w @ (x[:, :, None]*x[:, None, :]).reshape(len(j), 16)).reshape(-1, 4, 4)
        gram -= sx[:, :, None] * sx[:, None, :] / den[:, :, None]
        scale = mu**2 if weighted else np.ones_like(mu)
        lhs += gram*scale[:, :, None]
        rhs += (w @ (x*y[:, None]) - sx*mu)*scale/mu
    ans = np.linalg.solve(lhs, rhs[:, :, None])[:, 0, 0]
    # Verify both the real mask and sample reassignments using explicit intercepts.
    for i in ([0] if len(keep) == 1 else [0, 1, N]):
        d = data[keep[i]]
        j = d.index.to_numpy()
        a = np.column_stack((design[j], pd.get_dummies(d.visit, dtype=float)))
        w = d.w if weighted else pd.Series(1., index=d.index)
        m = (w*flux[j]).groupby(d.visit).transform("sum")/w.groupby(d.visit).transform("sum")
        root = np.sqrt(w.to_numpy())*m.to_numpy() if weighted else np.ones(len(d))
        b = np.linalg.lstsq(a*root[:, None], flux[j]/m.to_numpy()*root, rcond=None)[0]
        np.testing.assert_allclose(ans[i], b[0], atol=1e-11)
    return ans


def compare(rows, method, name, start, end, n0, n1):
    diff = start - end
    threshold = diff[0]
    sims = diff[1:]
    low, med, high = np.quantile(sims, [.025, .5, .975])
    count = int((sims >= threshold - 1e-13).sum())
    rows.append(dict(method=method, case=name, before=n0, after=n1, initial=start[0],
                     final=end[0], drop=threshold, low=low, median=med, high=high,
                     at_least=count, draws=N, tail=(1+count)/(1+N)))


def main():
    s = pd.read_csv(ROOT.parent/"remnant/scans.csv").sort_values("mjd").reset_index(drop=True)
    assert s.verified.all() and len(s) == 289
    t = pd.read_csv(ROOT.parent/"direct/target.csv").query("filled and radius==3.5")
    p = s[~s.r15].merge(t[["scan_id", "surface", "catalog"]], on="scan_id", validate="1:1")
    np.testing.assert_allclose(p.y, p.catalog)
    ranks = pd.read_csv(ROOT.parent/"attrition/ranks.csv").query("sample=='common'").set_index("cut")
    signal = harmonic(s)[:, 0]*((s.y*s.w).groupby(s.visit).transform("sum")
                               /s.w.groupby(s.visit).transform("sum")).to_numpy()
    rows = []
    rng = np.random.default_rng(1817)
    for method in ["rotate", "permute"]:
        lab = masks(s, method, rng)
        full = np.ones((1, len(s)), bool)
        y = s.y.to_numpy()
        a, b, c = (fit(s, y, keep, True) for keep in (full, lab < 2, lab < 1))
        np.testing.assert_allclose([a[0], b[0], c[0]], ranks.loc[["none","r15","r20"], "target"])
        n, m, k = len(s), (~s.r15).sum(), (~s.r20).sum()
        compare(rows, method, "total", a, c, n, k)
        compare(rows, method, "core", a, b, n, m)
        compare(rows, method, "annulus", b, c, m, k)
        for name, shift in [("flagged", .02*s.r20.to_numpy()), ("uniform", .006)]:
            f = y + signal*shift
            compare(rows, method, name, fit(s, f, full, True), fit(s, f, lab < 1, True), n, k)
        keep = masks(p, method, rng) < 1
        direct, catalog = [(fit(p, f, np.ones((1, len(p)), bool), False),
                            fit(p, f, keep, False)) for f in (p.surface.to_numpy(), p.catalog.to_numpy())]
        for name, (start, end) in [("direct", direct), ("catalog", catalog),
                                  ("difference", tuple(a-b for a,b in zip(direct,catalog)))]:
            compare(rows, method, name, start, end, len(p), (~p.r20).sum())
    result = pd.DataFrame(rows)
    result.to_csv(ROOT/"drops.csv", index=False, float_format="%.11g")
    print(result.to_string(index=False))


if __name__ == "__main__":
    main()
