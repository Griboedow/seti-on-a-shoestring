"""Compare candidate encodings on artificial data before reducing this sample."""

import json
from pathlib import Path

import numpy as np
from clock import draws, evidence, inject, standardize

PATTERNS = {
    "repeat": np.ones(8),
    "balanced": np.repeat([1, -1], 4),
    "parity": np.array([1, -1, -1, 1, -1, 1, 1, -1]),
}


def compare(trials=320):
    rng = np.random.default_rng(128433)
    records = []
    for trial in range(trials):
        noise = rng.normal(size=1024)
        start = int(rng.integers(32))
        key = rng.choice([-1, 1], 31 * 8)
        bit = rng.choice([-1, 1], 31)
        shifts = rng.integers(8, size=(511, 8))
        for amplitude in (0.0, 0.75, 1.0, 1.5, 2.0):
            for name, pattern in PATTERNS.items():
                x = inject(noise, amplitude, start, key, bit, pattern)
                e = standardize(evidence(x, pattern))
                m = e.sum(0)
                rank = 1 + np.sum(draws(e, shifts) >= m.max() - 1e-12)
                records.append((amplitude, name, rank, int(m.argmax()) == start))
    report = []
    for amp in sorted({r[0] for r in records}):
        for name in PATTERNS:
            rows = [r for r in records if r[:2] == (amp, name)]
            report.append(
                {
                    "amplitude": amp,
                    "template": name,
                    "trials": len(rows),
                    "p_under_005": sum(int(r[2] <= 25) for r in rows),
                    "p_under_001": sum(int(r[2] <= 5) for r in rows),
                    "alignment": sum(int(r[3]) for r in rows),
                }
            )
    return report


if __name__ == "__main__":
    report = compare()
    for r in report:
        print(*r.values())
    Path(__file__).with_suffix(".json").write_text(
        json.dumps(report, indent=2) + "\n", encoding="utf-8"
    )
