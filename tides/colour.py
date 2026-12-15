"""Can any synchronous temperature map make the March W3 wave this large?

Retrospective test. A non-negative multiplier gives an upper bound valid
for every map on a given surface. Check one bound against a full linear
program with independent fractions of every temperature in every cell.
"""

import numpy as np
import pandas as pd
from scipy import sparse
from scipy.optimize import linprog, minimize_scalar

from infrared import rotation
from observe import angle, rotate, save
from passbands import SPEED, K
from retrieve import PARENT, ROOT
from roche import Binary, shape


def paired():
    d = pd.read_csv(PARENT / "phase/wise.csv").query(
        "quality and source=='LHS1817' and run=='four' and band in [2,3]"
    )
    # Give the two passbands identical time sampling and regression weights.
    pairs = (
        d.pivot(
            index=["scan_id", "frame_num", "bjd"], columns="band", values="relative"
        )
        .dropna()
        .reset_index()
    )
    scans = pairs.groupby("scan_id")[["bjd", 2, 3]].mean().reset_index()
    assert len(pairs) == 13 and len(scans) == 12
    scans.columns = ["scan_id", "bjd", "W2", "W3"]
    a = angle(scans.bjd.to_numpy())
    X = np.column_stack([np.ones(len(a)), np.cos(a), np.sin(a)])
    y = scans[["W2", "W3"]].to_numpy()
    c = np.linalg.lstsq(X, y, rcond=None)[0]
    c = c[1:] / c[0]
    clock = pd.read_csv(PARENT / "epoch/rv.csv.gz")
    n = len(clock)
    rng = np.random.default_rng(51589)
    w = rng.multinomial(len(a), np.ones(len(a)) / len(a), size=n)
    used = (w > 0).sum(axis=1) >= 6
    M = X.T[None, :, :] * w[used, None, :]
    b = np.linalg.solve(M @ X, M @ y)
    u = b[:, 1:, :] / b[:, :1, :]
    delta = rotation(clock[used], scans.bjd.mean())
    rotated = np.column_stack([rotate(u[:, :, j], delta)[:, 0] for j in range(2)])
    drop = []
    for i in range(len(X)):
        take = np.arange(len(X)) != i
        p = np.linalg.lstsq(X[take], y[take], rcond=None)[0]
        drop.append(p[1] / p[0])
    scans[["omit_W2", "omit_W3"]] = drop
    scans.to_csv(
        ROOT / "paired_scans.csv",
        index=False,
        float_format="%.14g",
        lineterminator="\n",
    )
    stats = []
    for j, key in enumerate(["W2", "W3", "W3_minus_W2"]):
        v = rotated[:, j] if j < 2 else rotated[:, 1] - rotated[:, 0]
        main = c[:, j] if j < 2 else c[:, 1] - c[:, 0]
        lo, hi = np.quantile(v, [0.025, 0.975])
        stats.append(
            {
                "band": key,
                "C1": main[0],
                "S1": main[1],
                "resamples": len(v),
                "C1_lo": lo,
                "C1_hi": hi,
                "C1_sd": np.std(v),
            }
        )
    save(pd.DataFrame(stats), "paired.csv")
    print(pd.DataFrame(stats).to_string(index=False))
    return a, c[0], rotated


def basis(
    a,
    b=None,
    n=24,
    logg=5.0,
    hot=True,
    limb2=None,
    limb3=0.10,
    slope3=0.0,
    constant2=0.0,
    constant3=0.0,
    wide=False,
):
    # Each cell has a convex mixture of atmosphere templates sharing a normal.
    if b is None:
        b = Binary()
    table = pd.read_csv(ROOT / "ir_atmospheres.csv")
    grid = table[(table.logg == logg) & (hot | (table.temp <= 3200))].sort_values(
        "temp"
    )
    if not wide:
        grid = grid[grid.temp.between(2600, 3600)]
    temps = grid.temp.to_numpy()
    body = shape(b, n)
    norm = body["norm"]
    normals = np.vstack([norm, norm * [1.0, -1.0, 1.0]])
    area = np.tile(body["area"], 2) / 2.0
    view = np.column_stack(
        [
            np.cos(a) * b.sini,
            -np.sin(a) * b.sini,
            np.full(len(a), np.sqrt(1 - b.sini**2)),
        ]
    )
    mu = np.maximum(view @ normals.T, 0.0)
    W = np.linalg.pinv(np.column_stack([np.ones(len(a)), np.cos(a), np.sin(a)]))[:2]
    # The reference temperature is local, with small gravity and heating
    # corrections. Use the same multiplicative factor for each template.
    local = np.tile(body["hot"] / b.temperature, 2)
    result = []
    for band, const in [("W2", constant2), ("W3", constant3)]:
        rel = grid["relative_" + band].to_numpy()
        slope = np.gradient(np.log(rel), np.log(temps))
        # The W2 slopes are fits to PHOENIX intensities at 2600–3200 K.
        # Hold the last value above 3200 K. W3 slopes are sensitivity inputs.
        u = (
            np.interp(temps, [2600, 2800, 3000, 3200], [0.237, 0.195, 0.167, 0.151])
            if limb2 is None
            else np.full(len(temps), limb2)
        )
        if band == "W3":
            u = limb3 + slope3 * (3200 - temps) / 600.0
        coef = []
        for r, l, d, f in zip(rel, u, slope, grid["beam_" + band], strict=True):
            light = (4 * area * r * local**d) * mu * (1 - l + l * mu) / (1 - l / 3)
            light *= 1.0 + f * K / SPEED * np.sin(a[:, None])
            # Constant light in units of one undistorted 3200 K M star.
            # Approximate the white dwarf as 0.3% in either infrared band.
            light += (0.003 + const) * area / area.sum()
            coef.append(W @ light)
        arr = np.stack(coef, axis=1)
        assert np.min(arr[0], axis=0).sum() > 0.35
        result.append(arr)
    return result


def ceiling(two, three, q):
    # For any map with N2 / D2 <= q and any lambda>=0,
    # N3 / D3 <= [N3 - lambda (N2 - q D2)] / D3.
    # Maximize the right side over all maps by a finite fractional iteration.
    D2, N2 = two
    D3, N3 = three
    term = N2 - q * D2
    j = np.arange(D3.shape[1])

    def major(lam):
        numer = N3 - lam * term
        r = 0.0
        for _ in range(20):
            k = np.argmax(numer - r * D3, axis=0)
            value = numer[k, j].sum() / D3[k, j].sum()
            if abs(r - value) < 1.0e-12:
                # Affine surplus at the claimed bound is nonpositive to rounding.
                assert np.max(numer - value * D3, axis=0).sum() < 1.0e-10
                return value
            r = value
        raise ArithmeticError("Failed to bound fractional amplitude")

    opt = minimize_scalar(
        major, bounds=(0, 2.5), method="bounded", options={"xatol": 1.0e-7}
    )
    best = 0.0 if major(0.0) <= opt.fun else opt.x
    return major(best), best


def primal(two, three, q):
    # Direct Charnes-Cooper transform. z = 1 / D3 and g = z * f in each cell.
    D2, N2 = two
    D3, N3 = three
    nt, ncell = D2.shape
    cell = sparse.hstack([sparse.eye(ncell)] * nt + [-np.ones((ncell, 1))])
    eq = sparse.vstack([cell, sparse.csr_matrix(np.r_[D3.ravel(), 0.0][None, :])])
    rhs = np.r_[np.zeros(ncell), 1.0]
    ub = (np.r_[(N2 - q * D2).ravel(), 0.0])[None, :]
    fit = linprog(
        -np.r_[N3.ravel(), 0.0], A_ub=ub, b_ub=[0.0], A_eq=eq, b_eq=rhs, method="highs"
    )
    assert fit.success
    return -fit.fun


CASES = {
    "full": {},
    "cool": {"hot": False},
    "resolution": {"n": 36},
    "gravity_4.5": {"logg": 4.5},
    "gravity_5.5": {"logg": 5.5},
    "lower_mass": {"b": Binary(mass=0.747)},
    "higher_mass": {"b": Binary(mass=0.902)},
    "larger": {"b": Binary(radius=0.32)},
    "W3_uniform": {"limb3": 0.0},
    "W3_dark": {"limb3": 0.30},
    "W3_cooler_darker": {"limb3": 0.10, "slope3": 0.20},
    "W3_cooler_brighter": {"limb3": 0.10, "slope3": -0.20},
    "same_law": {"limb2": 0.15, "limb3": 0.15},
    "W2_continuum": {"constant2": 0.10},
    "both_continua": {"constant2": 0.05, "constant3": 0.27},
    "wide": {"wide": True},
    "wide_combined": {"wide": True, "constant2": 0.10, "slope3": -0.20},
}


def main():
    a, c, cloud = paired()
    # Full LP on a separate mesh checks the fast upper-bound calculation.
    x, y = basis(a, n=12)
    high, lam = ceiling(x, y, c[0])
    low = primal(x, y, c[0])
    print("Independent LP", low, "bound", high, "multiplier", lam)
    assert abs(high - low) < 1.0e-6
    rows = []
    bounds = []
    for label, par in CASES.items():
        x, y = basis(a, **par)
        # If D3 >= lambda D2 for every map and N2 >= 0, the bound at
        # q=0 also bounds N3/D3 - N2/D2, without fixing the W2 amplitude.
        r, lmb = ceiling(x, y, 0.0)
        den_margin = np.min(y[0] - lmb * x[0], axis=0).sum()
        # Round upwards so the affine surplus is strictly negative.
        safe = r + 1.0e-9
        excess = np.max(y[1] - lmb * x[1] - safe * y[0], axis=0).sum()
        assert den_margin > 0 and excess < 0
        bounds.append(
            {
                "case": label,
                "multiplier": lmb,
                "max_difference": safe,
                "min_margin": den_margin,
                "max_surplus": excess,
                "min_D2": x[0].min(axis=0).sum(),
                "min_D3": y[0].min(axis=0).sum(),
            }
        )
        for limit in [c[0], 0.075, 0.09, *np.arange(0.01, 0.111, 0.01)]:
            high, lam = ceiling(x, y, limit)
            rows.append(
                {
                    "case": label,
                    "cap_W2": limit,
                    "max_W3": high,
                    "multiplier": lam,
                    "at_observation": (limit == c[0]),
                }
            )
    df = pd.DataFrame(rows).drop_duplicates(["case", "cap_W2"])
    save(df, "limits.csv")
    save(pd.DataFrame(bounds), "certificate.csv")
    pd.DataFrame(cloud, columns=["C1_W2", "C1_W3"]).to_csv(
        ROOT / "paired_draws.csv.gz",
        index=False,
        float_format="%.10g",
        compression={"method": "gzip", "mtime": 0},
        lineterminator="\n",
    )
    print(df.query("at_observation").round(5).to_string(index=False))


if __name__ == "__main__":
    main()
