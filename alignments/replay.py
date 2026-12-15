"""Reproduce the TRAPPIST-1 analysis. Use --core to omit the 195 MB pixel file."""
import argparse
import os
from pathlib import Path
import subprocess
import sys

HERE = Path(__file__).resolve().parent


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--core", action="store_true", help="Run the main search without the optional pixel checks")
    args = parser.parse_args()
    scratch = HERE / "cache" / "runtime"
    env = dict(os.environ, OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1", OMP_NUM_THREADS="1",
               PYTHONUTF8="1", PYTHONDONTWRITEBYTECODE="1")
    for key, sub in [("TEMP", "temp"), ("TMP", "temp"), ("TMPDIR", "temp"),
                     ("MPLCONFIGDIR", "mpl"), ("XDG_CACHE_HOME", "cache")]:
        directory = scratch / sub
        directory.mkdir(parents=True, exist_ok=True)
        env[key] = str(directory)
    steps = ["sources", "orbit", "geometry", "search", "symmetric", "injections"]
    if not args.core:
        steps.extend(["apertures", "diagnostics", "transit_validation", "flare_phase", "figure"])
    steps.append("checks")
    for script in steps:
        cmd = [sys.executable, script+".py"]
        if args.core and script in ["sources","checks"]:
            cmd.append("--core")
        print("Running", script, flush=True)
        subprocess.run(cmd, check=True, env=env, cwd=HERE)


if __name__ == "__main__":
    main()
