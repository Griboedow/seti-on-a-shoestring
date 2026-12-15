"""Choose a fixed receiver sensitivity on simulated records only."""

import json
from pathlib import Path

import numpy as np
from model import contrasts, events, signed_test

HERE = Path(__file__).resolve().parent


def design():
    rng = np.random.default_rng(2026121502)
    noise = rng.normal(size=(512, 640))
    marks = np.zeros_like(noise)
    for row in marks:
        pos, sign = events(len(row), rng)
        row[pos] = sign
    trials = []
    for level in (0.0, 0.75, 1.0, 1.5, 2.0):
        for fitted in (0.75, 1.5, 2.25):
            d = contrasts(noise + marks * level, amp=fitted)
            rows = [signed_test(v) for v in d]
            trials.append(
                {
                    "injected": level,
                    "receiver": fitted,
                    "trials": len(rows),
                    "nominal": sum(r["p"] <= 0.05 for r in rows),
                    "strict": sum(r["p"] <= 0.025 / 127 for r in rows),
                    "median_z": float(np.median([r["z"] for r in rows])),
                }
            )
    return trials


if __name__ == "__main__":
    report = design()
    for r in report:
        print(*r.values())
    (HERE / "design.json").write_text(
        json.dumps(report, indent=2) + "\n", encoding="utf-8"
    )
