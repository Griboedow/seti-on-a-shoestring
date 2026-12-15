"""Audit the untouched-source split and replay all long-record tests offline."""

import argparse
import csv
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent


def read(relpath):
    with (HERE / relpath).open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream))


def launch(section, *args):
    subprocess.run([sys.executable, *args], cwd=HERE / section, check=True)


def audit(full=False):
    if not __debug__:
        raise RuntimeError("Enable assertions for the audit.")
    launch("data", "verify.py")
    launch("polarization", "replicate.py", "verify")
    launch("tail", "check.py")
    launch("response", "verify.py", *(["--full"] if full else []))
    launch("response", "key_errors.py")
    old = {r["name"] for r in read("../data/sample.csv")} | {"J0835-4510", "J0953+0755"}
    new = {r["name"]: r for r in read("data/catalog.csv")}
    accepted = {s for s, r in new.items() if r["status"] == "ok"}
    assert len(new) == 80 and old.isdisjoint(new)
    pol = {r["name"] for r in read("polarization/results.csv")}
    rec = read("response/scores.csv")
    original, pairs = [
        {r["name"] for r in rec if r["method"] == m} for m in ("replication", "pairs")
    ]
    assert pairs == original and len(rec) == 2 * len(original)
    assert pol == accepted - {"J1107-5907"}
    assert original == pol - {"J1850-0026"}
    assert len(old) == 194 and len(pol) == 78 and len(original) == 77
    assert {s for s in new if s not in accepted} == {"J1913+1011"}
    print(
        f"Verified {len(accepted)} usable stacks, {len(pol)} polarization and {len(pairs)} response targets."
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--full", action="store_true", help="Repeat all paired response injections"
    )
    audit(parser.parse_args().full)
