"""Reuse the original validated intake with a separate set of times and cache."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
BASE = HERE.parent
CACHE = HERE/"scratch"
sys.path.insert(0, str(BASE/"joint_radio"))
import inputs
sys.path.insert(0, str(HERE))

NEW = (100, 172, 244, 316)
older = set(inputs.collect.WINDOWS)
for folder, key in [("gj180_manifest.csv","windows"), ("blind_radio/new_manifest.csv","blocks"),
                    ("joint_radio/manifest.csv","blocks"), ("grammar_radio/manifest.csv","blocks"),
                    ("grammar_radio/recheck_manifest.csv","blocks")]:
    older.update(int(x) for r in inputs.read(BASE/folder) for x in r[key].split())
assert set(NEW).isdisjoint(older)
inputs.NEW = NEW
inputs.CACHE = CACHE
inputs.HERE = HERE

if __name__ == "__main__":
    inputs.fetch()
