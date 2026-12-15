"""Run the small, fixed-input spectral analysis from any working directory."""
import os
from pathlib import Path
import subprocess
import sys

HERE = Path(__file__).resolve().parent
STEPS = ("acquire", "signals", "visits", "controls", "alignment", "transfer", "figure", "checks")


def main():
    scratch = HERE / "cache" / "runtime"
    env = dict(os.environ, OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1",
               OMP_NUM_THREADS="1", PYTHONUTF8="1", PYTHONDONTWRITEBYTECODE="1")
    for key, sub in [("TEMP", "temp"), ("TMP", "temp"), ("TMPDIR", "temp"),
                     ("MPLCONFIGDIR", "mpl"), ("XDG_CACHE_HOME", "cache")]:
        directory = scratch / sub
        directory.mkdir(parents=True, exist_ok=True)
        env[key] = str(directory)
    for step in STEPS:
        print(f"Running {step}.py", flush=True)
        subprocess.run([sys.executable, f"{step}.py"], cwd=HERE, check=True, env=env)


if __name__ == "__main__":
    main()
