"""Offline cross-checks of the forecast, frozen shortlist and reported ranks."""

import hashlib

import numpy as np
import pandas as pd

from matched import EDGE, check_fft, frequency
from predict import NATIVE, ROOT, STEP, F, block, generate


def read(name):
    return pd.read_csv(ROOT / f"{name}.csv")


def forecast():
    a = read("anchors")
    original = read("predictions")
    new = generate(a)
    for key in ["name", "visit", "block", "kind"]:
        assert original[key].equals(new[key])
    for key in ["mid_hz", "rate_hz_s", "sigma_hz"]:
        np.testing.assert_allclose(original[key], new[key], atol=2e-6, rtol=0.0)
    assert len(original) == 3 * (41 + 5)
    assert block(F[0]) not in original.block.to_numpy()
    bands = np.sort(original.block.unique())
    assert len(bands) == 17
    return original, bands


def fixed(prediction):
    d = read("fixed")
    assert set(d.name) == set(prediction.name) and not d.name.duplicated().any()
    assert d["rank"].between(1, d.translations).all()
    np.testing.assert_allclose(d.p_rank, d["rank"] / d.translations, atol=1.0e-9)
    q = d[d.kind != "known"]
    assert len(q) == 41 and len(d) == 46
    np.testing.assert_allclose(
        q.p_adjusted, np.minimum(1.0, 41 * q["rank"] / q.translations), atol=1.0e-9
    )
    np.testing.assert_allclose(
        d.minimum, d[["z1", "z2", "z3"]].min(axis=1), atol=1.0e-6
    )
    pos = d[["positive1", "positive2", "positive3"]].min(axis=1)
    assert np.array_equal(
        d.passed, (d.p_adjusted <= 0.025) & (d.minimum >= 3) & (pos >= 10)
    )
    print(
        "Fixed", q.passed.sum(), "of", len(q), "pass. Largest minimum", q.minimum.max()
    )


def panels(bands):
    train = read("panels_train")
    test = read("panels_validate")
    assert set(train.visit) == {1, 2} and set(test.visit) == {3}
    combined = pd.concat([train, test], ignore_index=True)
    assert len(combined) == 51 and combined.data_sha256.nunique() == 51
    assert np.array_equal(combined.groupby("block").size().index.to_numpy(), bands)
    assert (combined.groupby("block").visit.nunique() == 3).all()
    assert (combined.channels == NATIVE).all() and (combined.integrations == 16).all()
    np.testing.assert_allclose(
        combined.first_hz, frequency(combined.block, 0), atol=1e-5, rtol=0.0
    )
    np.testing.assert_allclose(
        combined.last_hz, frequency(combined.block, NATIVE - 1), atol=1e-5, rtol=0.0
    )
    off = read("panels_off")
    assert set(off.scan) == {1, 3} and off.matched_pixels.sum() == 2 * 4096 * 16
    print("Remote frequency span (MHz)", len(bands) * NATIVE * STEP / 1.0e6)


def shortlist():
    expected = (ROOT / "training.sha256").read_text().split()[0]
    assert (
        hashlib.sha256(
            (ROOT / "training.csv").read_bytes().replace(b"\r\n", b"\n")
        ).hexdigest()
        == expected
    )
    d = read("training").merge(
        read("validation"), on=["block", "model", "rank"], validate="one_to_one"
    )
    assert len(d) == 17 * 3 * 50
    assert (d.groupby(["block", "model"]).size() == 50).all()
    assert d["index"].between(EDGE, NATIVE - EDGE - 1).all()
    assert (d["index"] % 4 == 0).all()
    np.testing.assert_allclose(
        frequency(d.block, d["index"]), d.mid1_hz, rtol=0.0, atol=2e-6
    )
    np.testing.assert_allclose(
        d.minimum, d[["z1", "z2", "z3"]].min(axis=1), atol=2.0e-8
    )
    q = np.sort(read("null_maxima").maximum.to_numpy())
    assert len(q) == 9999
    pp = (1 + len(q) - np.searchsorted(q, d.minimum, side="left")) / (len(q) + 1)
    np.testing.assert_allclose(d.p_family, pp, atol=1e-6)
    positive = d[["positive1", "positive2", "positive3"]].min(axis=1)
    assert np.array_equal(
        d.passed, (d.p_family <= 0.025) & (d.minimum >= 3) & (positive >= 10)
    )
    print(
        "Free-offset locations",
        d.passed.sum(),
        "of",
        len(d),
        "pass. Smallest corrected tail",
        pp.min(),
    )


def checks():
    local = read("local")
    np.testing.assert_allclose(local.p_same, local["rank"] / local.offsets, atol=1.0e-8)
    np.testing.assert_allclose(
        local.p_adjusted,
        np.minimum(1.0, 3 * np.maximum(local.p_same, local.p_blocks)),
        atol=3e-8,
    )
    d = read("off_wide")
    np.testing.assert_allclose(d.p_rank, d["rank"] / d["count"], atol=1e-9)
    assert set(d.reference_sigma) == {0, 4, 6, 8, 12}
    injection = read("injections")
    summary = read("sensitivity")
    for r in summary.itertuples():
        sel = injection[
            (injection.group == r.group) & (injection.fraction == r.fraction)
        ]
        assert sel.n.sum() == r.n and sel.n_recovered.sum() == r.n_recovered
        np.testing.assert_allclose(r.recovery, r.n_recovered / r.n, atol=1.0e-7)
    assert len(read("comb_remote_power")) == 102 and len(read("comb_local_power")) == 10
    assert read("catalog_mixtures").shape[0] == 134
    assert read("modulation_tracks").shape[0] * 2 == len(
        read("modulation_correlations")
    )
    assert len(read("comb_local_fold")) == 5
    assert all(
        (ROOT / name).is_file() for name in ("remote.png", "nearby.png", "drifts.png")
    )
    assert len(read("waterfalls")) == 144
    assert len(read("clock_fits")) == 15
    assert len(read("texture")) == 18 * 4
    assert len(read("leakage")) == 9
    assert len(read("block_controls")) == 17
    assert len(read("block_sensitivity")) == 17 * 4
    assert len(read("comb_remote_transfer")) == 51
    assert read("comb_remote_power").best_rate.isna().sum() == 2
    assert (read("off_choices").models.to_numpy() == [3, 15, 45]).all()
    assert len(read("local_null")) == 3


if __name__ == "__main__":
    check_fft()
    pred, blocks = forecast()
    panels(blocks)
    fixed(pred)
    shortlist()
    checks()
    print("Offline table checks passed.")
