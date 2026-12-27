"""Run the offline checks for the multi-day dimming studies from any directory."""

import os
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
SCRIPTS = (
    "recovery/verify",
    "spans/verify",
    "survey/verify",
    "k2/verify",
    "palomar/verify",
)


def run():
    env = dict(
        os.environ, OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1", PYTHONDONTWRITEBYTECODE="1"
    )
    env.pop("PYTHONOPTIMIZE", None)
    for check in SCRIPTS:
        path = HERE / (check + ".py")
        print(f"\nChecking {path.relative_to(HERE)}", flush=True)
        subprocess.run([sys.executable, "-Werror", str(path)], check=True, cwd=HERE.parent, env=env)
    print(f"\nAll {len(SCRIPTS)} offline checks passed.")


if __name__ == "__main__":
    run()
