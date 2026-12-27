"""Run the offline checks for the isolated-dip investigation from any directory."""

import os
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
SCRIPTS = (
    "gaia/verify",
    "sky/verify",
    "sky/audit",
    "sky/test_frames",
    "sky/images_check",
    "sky/independent",
    "baseline/verify",
    "baseline/profiles",
    "baseline/duration_check",
    "repeat/verify",
    "repeat/southern_check",
    "repeat/host_check",
    "ground/verify",
    "secondary/raw_check",
    "secondary/verify",
    "south/verify",
    "late/verify",
    "kepler/verify",
    "infrared/verify",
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
