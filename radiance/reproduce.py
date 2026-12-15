"""Run all data and numerical checks from this project's working tree."""

import os
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent
SCR = ROOT / "scratch"
STEPS = [
    "sources",
    "observations",
    "thermal",
    "mixtures",
    "examples",
    "limits",
    "geometry",
    "grains",
    "trough",
    "robustness",
    "verify",
    "figure",
]


def main():
    env = dict(
        os.environ, OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1", PYTHONUTF8="1"
    )
    for key, sub in [
        ("TEMP", "temp"),
        ("TMP", "temp"),
        ("TMPDIR", "temp"),
        ("MPLCONFIGDIR", "mpl"),
        ("XDG_CACHE_HOME", "cache"),
        ("XDG_CONFIG_HOME", "config"),
        ("ASTROPY_CACHE_DIR", "astropy"),
        ("ASTROPY_CONFIG_DIR", "astropyconfig"),
    ]:
        (SCR / sub).mkdir(parents=True, exist_ok=True)
        env[key] = str(SCR / sub)
    for step in STEPS:
        print(f"Running {step}.py", flush=True)
        subprocess.run(
            [sys.executable, "-B", step + ".py"], check=True, cwd=ROOT, env=env
        )


if __name__ == "__main__":
    main()
