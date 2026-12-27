"""Reproduce the original Gaia splits and save just the validation projections."""
from pathlib import Path
import sys

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
OLD = HERE.parents[1] / "companions"
sys.path.insert(0, str(OLD))
from retrieve_epochs import fetch, rr
from epochs import Search, curve, harmonic, residual


def main():
    client = rr.Client()
    inputs = pd.read_csv(OLD / "epoch_inputs.csv", dtype={"source_id":str})
    original = pd.read_csv(OLD / "epochs.csv").set_index("code")
    parts = []
    for code in ("C48", "BH1", "C23"):
        row = inputs[inputs.code == code].iloc[0]
        _, n, digest = fetch(client, row.source_id, datalink=True)
        assert n == row.visits and digest == row.sha256
        z = curve(row.source_id)
        fit = Search(z)
        period, b, _, _ = fit.best(z.y)
        v = fit.v
        d = z.x[v]
        x = residual(fit.qv, harmonic(z.t[v], d, period) @ b)
        y = residual(fit.qv, z.y[v])
        assert np.isclose(period, original.loc[code, "period"])
        assert np.isclose((2*y-x)@x, original.loc[code, "valid_gain"])
        if code == "C48":
            ref = pd.read_csv(OLD / "c48_validation.csv")
            np.testing.assert_array_equal(z.tid[v], ref.transit_id)
            np.testing.assert_allclose(x, ref.predicted_mas, atol=1e-8)
            np.testing.assert_allclose(y, ref.measured_mas, atol=1e-8)
        out = pd.DataFrame(dict(code=code, transit=z.tid[v], group=z.g[v], period=period,
                                pred=x, measured=y))
        for j in range(d.shape[1]):
            out[f"d{j}"] = d[:, j]
        parts.append(out)
    pd.concat(parts).to_csv(HERE / "visits.csv", index=False, float_format="%.14g")


if __name__ == "__main__":
    main()
