"""Check Viterbi paths by enumeration and replay all trial records offline."""

import csv
import json
import math

import numpy as np
import recover as rec


def exhaustive(x):
    """Direct event-time enumeration without the decoder's state recursion."""
    candidates = []
    path = np.zeros(len(x), dtype=np.int8)

    def emit(t, score):
        if t >= len(x):
            candidates.append((score, path.copy()))
            return
        for sign, delay in ((1, 2), (-1, 5)):
            path[t] = sign
            # Independent Gaussian log density ratio and the equal sign prior.
            weight = 0.5 * (x[t] ** 2 - (x[t] - sign * 1.5) ** 2) - math.log(2)
            emit(t + delay, score + weight)
        path[t] = 0

    for onset, prior in enumerate((2, 2, 1, 1, 1)):
        emit(onset, math.log(prior / 7))
    best = max(v for v, _ in candidates)
    return best, [p for v, p in candidates if abs(v - best) < 1e-12]


def decoder_checks():
    rng = np.random.default_rng(16731)
    for length in (1, 4, 8, 13, 17):
        x = rng.normal(size=(11, length))
        x[0] = 0
        paths, scores = rec.viterbi(x)
        for row, path, value in zip(x, paths, scores):
            best, optima = exhaustive(row)
            assert math.isclose(value, best, abs_tol=1e-12, rel_tol=1e-12)
            assert any(np.array_equal(path, optimum) for optimum in optima)
    # A strong unambiguous train crosses several block boundaries, in either convention.
    raw = rng.normal(0, 0.08, size=(2, 384))
    t, signs = rec.model.events(raw.shape[1], rng)
    truth = np.zeros_like(raw, dtype=np.int8)
    truth[0, t], truth[1, t] = signs, -signs
    raw += 3 * truth
    scaled = rec.normalize(raw)
    expected = rec.model.standardize(raw.reshape(2, -1, 32)[:, :, 2:30])
    np.testing.assert_array_equal(scaled.reshape(2, -1, 32)[:, :, 2:30], expected)
    np.testing.assert_array_equal(rec.normalize(np.zeros_like(raw)), np.zeros_like(raw))
    # Test the path alone using uncluttered, already standardized inputs.
    path, _ = rec.viterbi(3.0 * truth * np.array([[1], [-1]]))
    np.testing.assert_array_equal(path, np.stack((truth[0], truth[0])))
    mapping, _, _ = rec.decode(raw, np.array([0.0, -1.0]))
    np.testing.assert_array_equal(mapping, [1, -1])
    print("All 55 exhaustive paths, both sign conventions and normalization checks passed.")


def compare_screen():
    data = rec.survey.intensities(rec.survey.ARCHIVES["new"])
    pre = rec.survey.controls()
    for name in (min(data), max(data)):
        rows, x, truth = rec.insertions(name, data[name])
        batched = rec.screen(x, pre.get(name), len(data))
        for i, row in enumerate(rows):
            paired = i ^ 4
            assert rows[paired]["trial"] == row["trial"]
            np.testing.assert_array_equal(abs(truth[i]), abs(truth[paired]))
            assert truth[i].sum() == truth[paired].sum()
            if row["kind"] == "linked":
                t = np.flatnonzero(truth[i])
                assert 0 <= t[0] < 5
                delays = np.where(truth[i, t] * row["convention"] > 0, 2, 5)
                np.testing.assert_array_equal(np.diff(t), delays[:-1])
                assert t[-1] + delays[-1] >= len(truth[i])
            direct = rec.survey.analyze(name, x[i], pre.get(name), "new", len(data))
            for key, value in batched[i].items():
                if key != "nominal":
                    assert direct[key] == value
    print("The 64 endpoint trials reproduce survey.analyze and the paired message schedule.")


def replay():
    actual, report = rec.run()
    with (rec.HERE / "trials.csv").open(newline="", encoding="utf-8") as f:
        reader = csv.DictReader(f)
        assert reader.fieldnames == list(actual[0])
        saved = list(reader)
    assert len(saved) == len(actual) == report["eligible"] * 4 * len(rec.HEIGHTS) * 2
    for row, expected in zip(actual, saved):
        for key, text in expected.items():
            value = row.get(key)
            if value is None:
                assert text == ""
            elif isinstance(value, float):
                assert math.isclose(float(text), value, rel_tol=1e-12, abs_tol=1e-14)
            else:
                assert text == str(value)
    assert report == json.loads((rec.HERE / "summary.json").read_text())
    print("Replayed all", len(actual), "trials and the saved summary.")


if __name__ == "__main__":
    decoder_checks()
    compare_screen()
    replay()
