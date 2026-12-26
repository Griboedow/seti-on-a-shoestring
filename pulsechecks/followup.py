"""Descriptive audit of the failed fixed-sum prediction. Keep article data local."""

import json
import sys
from io import BytesIO

import numpy as np

from search import CHAOS, HERE, table, wings

sys.path.insert(0, str(CHAOS / "paired_pulses"))
import extract


def digitized():
    path = HERE / "scratch" / extract.SOURCE.name
    if not path.exists():
        import requests

        response = requests.get(extract.URL, timeout=(15, 60))
        response.raise_for_status()
        assert extract.sha(response.content) == extract.SOURCE_SHA
        path.parent.mkdir(exist_ok=True)
        path.write_bytes(response.content)
    text, audit = extract.extract(path.read_bytes())
    assert audit == json.loads(extract.AUDIT.read_text())
    return np.loadtxt(BytesIO(text), delimiter=",", skiprows=1, usecols=(1, 2))


def contrasts(timeseries, reducer):
    pairs = timeseries.reshape(-1, 16, 2)
    return reducer(pairs[..., 0] - pairs[..., 1], axis=1)


def lag(left, right, t, frequency):
    wave = np.exp(-2j * np.pi * t * frequency)
    a = wave @ (left - left.mean())
    b = wave @ (right - right.mean())
    return np.rad2deg(np.angle(b * a.conjugate()))


def audit():
    start, stop = 1024, 3872
    with np.load(CHAOS / "parkes_count/gates.npz") as archive:
        d, s = [x[start:stop].sum(axis=1) for x in wings(archive["on"])]
    parkes, fast = digitized()[start - 1 : stop - 1].T
    rows = []
    for reducer in (np.mean, np.median):
        ref = contrasts(s, reducer)
        for label, series in zip(("D", "S", "Parkes", "FAST"), (d, s, parkes, fast)):
            c = contrasts(series, reducer)
            assert len(c) == 89
            rows.append(
                {
                    "series": label,
                    "statistic": reducer.__name__,
                    "positive": (c > 0).sum(),
                    "ties": (c == 0).sum(),
                    "median": np.median(c),
                    "first": np.median(c[:44]),
                    "last": np.median(c[44:]),
                    "same_as_S": (np.sign(c) == np.sign(ref)).sum(),
                }
            )
    table("parity.csv", rows)
    left, right = (s + d) / 2, (s - d) / 2
    t = np.arange(len(s))
    frequencies = np.fft.rfftfreq(len(s))[-33:]
    rows = []
    for label, series in (("D", d), ("S", s)):
        amplitudes = np.abs(np.fft.rfft(series)[-33:])
        freq = frequencies[amplitudes.argmax()]
        phases = [
            lag(left[sl], right[sl], t[sl], freq)
            for sl in (slice(None, 44 * 32), slice(44 * 32, None))
        ]
        rows.append(
            {
                "series": label,
                "strongest": freq,
                "stronger_bins": (amplitudes > amplitudes[-1]).sum(),
                "exact_over_largest_neighbor": amplitudes[-1] / max(amplitudes[:-1]),
                "phase_first_deg": phases[0],
                "phase_last_deg": phases[1],
            }
        )
    table("neighbors.csv", rows)


if __name__ == "__main__":
    audit()
