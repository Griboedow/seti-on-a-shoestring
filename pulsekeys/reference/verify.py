"""Run a network-free audit of the new pulsar doublet study."""

import argparse
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent


def run(section, *args):
    subprocess.run([sys.executable, *args], cwd=HERE / section, check=True)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions for the audit.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--full",
        action="store_true",
        help="Repeat the 65,535-draw source tests and signal injections",
    )
    options = parser.parse_args()
    run("data", "verify.py")
    run("controls", "calibrate.py", "--verify")
    run("search", "verify.py", *(["--full"] if options.full else []))
    print("Verified the transmitted-reference study from reduced data.")
