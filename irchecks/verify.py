"""Check the transfer scores by fitting explicit scan-direction intercepts."""
import numpy as np
import pandas as pd

from checks import HERE, Series, TESTS, data, inject


def verify_models():
    # A perfect signal must transfer despite unrelated offsets per direction.
    t = np.arange(21)/2 + .01*np.sin(np.arange(21))
    direction = np.cos(2*np.pi*t) >= 0
    for test in TESTS:
        x, y = inject(test, .05, .73, -1, t)
        halves = []
        for mask, sign in ((t < 5, 1), (t >= 5, -1)):
            offset = direction[mask]*sign
            halves.append(Series(t[mask], direction[mask], x[mask]+offset, y[mask]-offset))
        a, b = halves
        params, ok = a.fit(test)
        assert ok
        for half in halves:
            assert half.enough(test)
            np.testing.assert_allclose(half.evaluate(test, params), 1.)


def residual(y, matrix):
    return y - matrix @ np.linalg.lstsq(matrix, y, rcond=None)[0]


def verify_scores():
    scores = pd.read_csv(HERE / "scores.csv").set_index(["name", "test"])
    checked = 0
    for group, name, d, x, y in data():
        if name not in scores.index.levels[0]:
            continue
        t = (d - d[0])/365.25
        for test, row in scores.loc[name].iterrows():
            k = row.coefficient
            if test == "loop":
                z = (k - 1j*row.sine)*np.exp(1j*np.pi*t)
                pairs = [(x, z.real), (y, row.sign*z.imag)]
            elif test == "fade":
                pairs = [(x, k*t), (y, k*t)]
            else:
                pairs = [(y, k*x)]
            for mask, expected in ((d < 58474, row.early), (d >= 58494, row.late)):
                matrix = np.column_stack((np.ones(mask.sum()), np.sign(np.cos(2*np.pi*t[mask]))))
                losses = []
                for observed, forecast in pairs:
                    delta = residual((observed - forecast)[mask], matrix)
                    base = residual(observed[mask], matrix)
                    losses.append((delta @ delta)/(base @ base))
                np.testing.assert_allclose(1-max(losses), expected, atol=1e-7)
            checked += 1
    assert checked == len(scores) == 268
    print(f"Verified ideal transfers and both time ranges for {checked} rows.")


if __name__ == "__main__":
    verify_models()
    verify_scores()
