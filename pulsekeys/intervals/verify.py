"""Replay the interval experiment and its physical checks without network access."""

import os
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent


def run(section, *args):
    env = dict(
        os.environ, OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1", OMP_NUM_THREADS="1"
    )
    subprocess.run([sys.executable, *args], cwd=HERE / section, check=True, env=env)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions for the audit.")
    run("data", "verify.py")
    run("controls", "calibrate.py", "--verify")
    run("controls", "diagnostic.py", "--verify")
    run("search", "verify.py")
    run("instrument", "verify.py")
    run("parkes", "verify.py")
    run("recovery", "verify.py")
    print("Replayed the interval study, controls and signal recovery.")
