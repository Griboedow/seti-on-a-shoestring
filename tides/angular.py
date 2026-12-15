"""How far can spatially variable W3 limb darkening weaken the colour test?"""

import numpy as np
import pandas as pd
from scipy import sparse
from scipy.optimize import linprog

from colour import basis, ceiling
from observe import angle, save
from retrieve import ROOT


def possible(x, y, target):
    # Test the two signed cosines only. Sines and higher harmonics are free.
    cols = []
    for arr, c in zip([x, y], target, strict=True):
        cols.append((arr[1] - c * arr[0]).ravel())
    nt, ncell = x[0].shape
    equal = sparse.vstack(
        [
            sparse.hstack([sparse.eye(ncell)] * nt),
            sparse.csr_matrix(np.stack(cols) * 1000.0),
        ]
    )
    rhs = np.r_[np.ones(ncell), 0.0, 0.0]
    ans = linprog(np.zeros(nt * ncell), A_eq=equal, b_eq=rhs, method="highs")
    if ans.status == 2:
        return False
    assert ans.success
    f = ans.x.reshape(nt, ncell)
    measured = np.array([(arr[1] * f).sum() / (arr[0] * f).sum() for arr in [x, y]])
    assert np.max(abs(measured - target)) < 1.0e-7
    return True


def main():
    a = angle(pd.read_csv(ROOT / "paired_scans.csv").bjd.to_numpy())
    target = pd.read_csv(ROOT / "paired.csv").C1.to_numpy()[:2]
    rows = []
    for low, high in [(0.0, 0.20), (-0.10, 0.30), (-0.25, 0.45), (-0.50, 0.70)]:
        u, v = basis(a, limb3=low)
        uu, vv = basis(a, limb3=high)
        # At fixed disk-integrated flux a linear limb law is a convex
        # combination of the intensity laws at the two endpoint coefficients.
        x, y = np.hstack([u, uu]), np.hstack([v, vv])
        r, lmb = ceiling(x, y, 0.0)
        margin = np.min(y[0] - lmb * x[0], axis=0).sum()
        assert margin > 0
        high3, _ = ceiling(x, y, target[0])
        witness = possible(x, y, target)
        rows.append(
            {
                "u_min": low,
                "u_max": high,
                "margin": margin,
                "upper_difference": r,
                "cap_W2": target[0],
                "max_W3": high3,
                "can_match_two_cosines": witness,
            }
        )
    df = pd.DataFrame(rows)
    print(df.round(6).to_string(index=False))
    save(df, "free_limb.csv")


if __name__ == "__main__":
    main()
