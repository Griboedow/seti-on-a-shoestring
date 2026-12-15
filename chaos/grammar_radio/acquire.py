"""Reuse the preceding intake checks with distinct blocks and a private cache."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
BASE = HERE.parent
CACHE = HERE/"scratch"
sys.path.insert(0, str(BASE/"joint_radio"))
import inputs
sys.path.insert(0, str(HERE))

NEW = (48, 120, 192, 264)
assert set(NEW).isdisjoint((72, 144, 216, 288, *inputs.collect.WINDOWS,
                            36, 132, 228, 324, *range(20, 381, 24)))
inputs.NEW = NEW
inputs.CACHE = CACHE
inputs.HERE = HERE

if __name__ == "__main__":
    inputs.fetch()
