"""Rebuild one or all radio studies in a temporary directory and compare bytes.

Run python replay.py [study ...] using the repository environment. The full
run needs g++ (C++17), Poppler's pdftocairo and about 1.2 GB of public input
files. Missing inputs are downloaded serially. Only raw inputs are reused in
scratch. Numerical library, font and renderer versions can affect exact bytes.
"""

import argparse
import os
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
CACHE = HERE / "scratch"
RAW = (
    "stars.dat",
    "radio.dat",
    "SRSC_TARS.csv",
    "NANOGrav15yr_PulsarTiming_v2.1.0.tar.gz",
    "ar_files.zip",
    "J1810_archives.zip",
    "Appendix-408spectra.pdf",
    "J1839_ToA.tim",
    "apjsad7d80t[347]_mrt.txt",
    "SB*_askap.pkl",
    "*ATCA.pkl",
    "*PTUSE_MKT.dat",
    "*MKT.npy",
)
STEPS = {
    "thirds": "reduce search verify",
    "photocenter": "reduce quality radius verify",
    "bands": "reduce search verify",
    "shadow": "reduce search verify figure",
    "lens": "reduce snr search verify figure visibility",
    "multiples": "reduce search verify figure",
    "conjugate": "reduce search coverage verify figure",
    "poles": "reduce search verify figure",
    "reflector": "reduce signal_model search verify figure",
    "sidebands": "extract search verify figure",
    "splitter": (
        "inputs search/choose search/check search/sensitivity controls motion/fit "
        "motion/check verify figure coherence verify_rank bandwidth imaging faraday "
        "verify_faraday plot_faraday geometry leakage"
    ),
    "winding": "inputs search recovery dispersion recovery/aligned verify figure",
}


def link_inputs(source, destination):
    for pattern in RAW:
        for path in source.glob(pattern):
            link = destination / path.name
            if not link.exists():
                link.hardlink_to(path)


def stage(root):
    for pattern in ["fetch.py", "poles/inputs.json", "*/*.py", "*/*.cpp"]:
        for path in HERE.glob(pattern):
            if path.parent.name == "scratch":
                continue
            copy = root / path.relative_to(HERE)
            copy.parent.mkdir(parents=True, exist_ok=True)
            shutil.copyfile(path, copy)
    (root / "scratch").mkdir()
    link_inputs(CACHE, root / "scratch")


def products(folder):
    return {
        f.name
        for f in folder.iterdir()
        if f.suffix in {".csv", ".gz", ".json", ".npz", ".png"}
        and f.name != "inputs.json"
    }


def replay(root, studies):
    env = os.environ.copy()
    for key in (
        "OPENBLAS_NUM_THREADS",
        "OMP_NUM_THREADS",
        "MKL_NUM_THREADS",
        "NUMEXPR_NUM_THREADS",
    ):
        env[key] = "1"
    errors = []
    count = 0
    for study in studies:
        src = HERE / study
        run = root / study
        print(f"Running {study}", flush=True)
        for job in STEPS[study].split():
            script, *args = job.split("/")
            subprocess.run(
                [sys.executable, "-B", script + ".py", *args],
                cwd=run,
                env=env,
                check=True,
            )
            link_inputs(root / "scratch", CACHE)
        expected = products(src)
        actual = products(run)
        mismatch = expected ^ actual
        for file in expected & actual:
            if (src / file).read_bytes() != (run / file).read_bytes():
                mismatch.add(file)
        count += len(expected)
        errors.extend(study + "/" + file for file in sorted(mismatch))
        print(
            study, len(expected), "products, differences", sorted(mismatch), flush=True
        )
    if errors:
        raise SystemExit("Differences in " + ", ".join(errors))
    print(f"All {count} products in {len(studies)} studies matched byte for byte.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("studies", nargs="*", metavar="study", help=", ".join(STEPS))
    selected = parser.parse_args().studies or list(STEPS)
    for study in selected:
        if study not in STEPS:
            parser.error("Unknown study " + study)
    CACHE.mkdir(exist_ok=True)
    with tempfile.TemporaryDirectory(dir=CACHE) as tmp:
        root = Path(tmp)
        stage(root)
        replay(root, selected)


if __name__ == "__main__":
    main()
