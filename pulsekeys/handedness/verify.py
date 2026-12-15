"""Independent geometry and indexing checks. No network or raw archive is needed."""

import json

import numpy as np
from evaluate import frozen, individual_p, population, replay
from measure import GRIDS, HERE, determinant, reduce_gate, select_gates


def reference(x, w, offset):
    n = len(x)
    frames = 96 // (6 * w) - 1
    slots = (
        x[:, offset : offset + frames * 6 * w].reshape(n, frames, 2, 3, w, 3).mean(-2)
    )
    a, b = np.moveaxis(np.sign(np.linalg.det(slots)), -1, 0)

    def by_block(arr):
        return arr.reshape(64, -1).sum(1)

    # Compute the two within-pulse products and subtract both exchanged products.
    delta = a[::2] * b[::2] + a[1::2] * b[1::2] - a[::2] * b[1::2] - a[1::2] * b[::2]
    return np.column_stack((by_block(a * b), by_block(delta)))


def self_test():
    rng = np.random.default_rng(4617)
    a = rng.normal(size=(512, 96, 3))
    c, ties = reduce_gate(a)
    assert c.shape == (64, 42, 2) and ties == 0
    for j, (w, o) in enumerate(GRIDS):
        np.testing.assert_array_equal(reference(a, w, o), c[:, j])
    q, _ = np.linalg.qr(rng.normal(size=(3, 3)))
    np.testing.assert_array_equal(c, reduce_gate(a @ q)[0])
    np.testing.assert_array_equal(c, reduce_gate(a[..., ::-1])[0])
    b = a.copy().reshape(len(a), 16, 2, 3, 3)
    h = np.sign(determinant(b[..., 0, :], b[..., 1, :], b[..., 2, :]))
    b[:, :, 1, 2, :] *= np.prod(h, -1)[:, :, None]
    coded = reduce_gate(b.reshape(a.shape))[0]
    run = frozen(np.array([[coded, c], [c, c]]), [512, 512])
    assert run["chosen"][0] == 0
    assert run["rates"][0, 0] == 1
    assert individual_p(run["hold"])[0, 0] == 1 / 65536
    assert (individual_p(np.zeros((1, 2, 32))) == 1).all()
    assert (population(np.zeros((2, 2, 32)))["p"] == 1).all()
    assert select_gates(
        {"windows": {"on": [[0.45, 0.55]], "off": [[0, 0.40], [0.60, 1]]}}
    )[0] in (464, 465)
    print("All 42 grids, rotation, reflection, embedded sign rule and ties passed.")


if __name__ == "__main__":
    self_test()
    if (HERE / "sensitivity.json").is_file():
        from inject import replay as replay_injections

        saved_trials = json.loads((HERE / "sensitivity.json").read_text())
        rebuilt = replay_injections()
        assert len(saved_trials) == len(rebuilt)
        for actual, expected in zip(rebuilt, saved_trials):
            np.testing.assert_allclose(
                actual.pop("mean_rate"), expected.pop("mean_rate")
            )
            assert actual == expected
        print("Reproduced the paired sensitivity summaries.")
    if (HERE / "summary.json").is_file():
        rows, fresh = replay()
        stored = json.loads((HERE / "summary.json").read_text())
        for key in (
            "sources",
            "excluded",
            "rotations",
            "validation_frames_per_gate",
            "passes",
        ):
            assert stored[key] == fresh[key]
        for key in ("z", "p", "leave_one_min", "leave_one_max"):
            np.testing.assert_allclose(
                fresh["population_on_off"][key],
                stored["population_on_off"][key],
                atol=1e-10,
            )
        import csv

        with (HERE / "results.csv").open() as f:
            saved = list(csv.DictReader(f))
        assert len(rows) == len(saved)
        for actual, expected in zip(rows, saved):
            assert actual["name"] == expected["name"]
            for key in actual.keys() - {"name"}:
                np.testing.assert_allclose(
                    actual[key], float(expected[key]), atol=1e-10
                )
        print("Offline results reproduced for", len(rows), "pulsars.")
