"""Audit newly selected times for a flagged cell and two interference controls."""
from concurrent.futures import ProcessPoolExecutor
from acquire import HERE, CACHE, NEW, inputs

TIMES = (82, 154, 226, 298)
GROUPS = (25, 18, 22)
assert set(TIMES).isdisjoint((72,144,216,288,*NEW,*inputs.collect.WINDOWS,
                              36,132,228,324,*range(20,381,24)))
EXTRA = CACHE/"recheck"


def rows():
    return [r for r in inputs.schedule() if r["group"] in GROUPS]


def acquire(r):
    inputs.collect.WINDOWS = TIMES
    inputs.collect.CACHE = EXTRA
    return dict(**inputs.collect.retry(r), blocks=" ".join(map(str, TIMES)))


if __name__ == "__main__":
    EXTRA.mkdir(parents=True, exist_ok=True)
    with ProcessPoolExecutor(5) as pool:
        out = list(pool.map(acquire, rows()))
    path = HERE/"recheck_manifest.csv"
    if path.exists():
        assert [r["sha256"] for r in inputs.read(path)] == [r["sha256"] for r in out]
    inputs.save(path, out)
