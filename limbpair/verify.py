"""Check the radial integral independently and replay decisions."""
import numpy as np
import pandas as pd

from fit import HERE, archive, analyze, disk, forecast, SEP, VISITS
from transfer import assess, draw


def geometry():
    p = .07
    z = np.linspace(.08, 1.2, 701)
    a = np.arccos(np.clip((z**2+1-p**2)/(2*z), -1, 1))
    b = np.arccos(np.clip((z**2+p**2-1)/(2*z*p), -1, 1))
    full = (a-np.sin(a)*np.cos(a)+p**2*(b-np.sin(b)*np.cos(b)))/np.pi
    np.testing.assert_allclose(disk(z, p, 0., 0.), full, atol=4.e-8)
    for visit in VISITS:
        with archive() as f:
            d, state = analyze(f, visit)
        eye = (state["responses"]@(state["templates"][:, 0]-state["templates"][:, 1]).T)/2
        np.testing.assert_allclose(eye.diagonal(), np.ones(4))
        np.testing.assert_allclose(state["responses"]@state["base"], np.zeros(4), atol=1e-8)


def tables():
    early, late = [pd.read_csv(HERE/(tag+".csv")) for tag in ["early", "late"]]
    result = forecast(early)
    saved = pd.read_csv(HERE/"forecast.csv")
    pd.testing.assert_frame_equal(result, saved, check_exact=False, check_dtype=False)
    combined = pd.concat([early, late])
    y = combined.estimated.to_numpy().reshape(4, 4)
    err = combined.sigma.to_numpy().reshape(4, 4)
    k = SEP.index(saved.spacing.iloc[0])
    summary = assess(y, err, k)
    got = pd.read_csv(HERE/"transfer.csv").iloc[0]
    for key, value in summary.items():
        np.testing.assert_allclose(got[key], value)
    rng = np.random.default_rng(349)
    sample = y[:, None, :]+rng.normal(size=(4, 100, 4))*err[:, None, :]
    passed, signs, choices = draw(sample, err)
    for i, x in enumerate(sample.transpose(1, 0, 2)):
        record = assess(x, err, choices[i])
        assert record["passed"] == passed[i] and record["direction"] == signs[i]
    checks = pd.read_csv(HERE/"controls.csv")
    difference = checks.pivot(index=["visit", "spacing"], columns="method", values="estimated")
    assert np.max(abs(difference.resolution-difference.primary)) < 1.e-4


if __name__ == "__main__":
    geometry()
    tables()
    print("Verified disk geometry, weights and choices.")
