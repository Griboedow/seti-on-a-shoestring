"""Verify archived decisions and control counts without telescope downloads."""
from collections import Counter
import json
import math
import statistics

from search import HERE, NEW, H, verify_lock, read, assignment_test, schedule
from recovery import CASES, PLACEMENTS, summarize


def main():
    verify_lock()
    files = read(HERE / "new_manifest.csv")
    for row, f in zip(schedule(), files, strict=True):
        assert row["key"] == f["key"] and row["md5"] == f["md5"]
        assert row["original_sha256"] != f["sha256"]
        assert tuple(map(int, f["blocks"].split())) == NEW
    forecasts = read(HERE / "forecast.csv")
    test = read(HERE / "validation.csv")
    directions = read(HERE / "directions.csv")
    assert len(forecasts) == len(test) == 64 and len(files) == len(directions) == 48
    for r, v in zip(forecasts, test, strict=True):
        assert all(r[k] == v[k] for k in ("star", "swap", "tile", "clock"))
        assert float(r["h_samples"]) == H[int(r["clock"])]
        n = int(v["cells"])
        assert n == int(v["tiles"]) * len(H)
        if v["outcome"] == "unavailable":
            continue
        assert min(int(r["tiles"]), int(v["tiles"])) >= 48
        passed = (int(v["positive_wins"]) == 3 and
                  max(int(v["rank_t"]), int(v["rank_d"])) <= .05 * n / 8 and
                  int(v["rank_b"]) > .05 * n)
        assert v["outcome"] == ("pass" if passed else "failed")
        assert float(v["quality"]) == min(float(v["t"]), float(v["d"]))
        if int(r["swap"]) == 0:
            s = [float(a["score"]) for a in directions if a["star"] == r["star"]]
            assert len(s) == 6
            assert sum(a > 0 and a > b for a, b in zip(s[::2], s[1::2])) == int(v["positive_wins"])
            for name, x in [("t", s[::2]), ("b", s[1::2]),
                            ("d", [a - b for a, b in zip(s[::2], s[1::2])])]:
                assert math.isclose(statistics.median(x), float(v[name]), abs_tol=2e-8)
    assert assignment_test(test) == json.loads((HERE / "swaps.json").read_text())
    shared = read(HERE / "shared_clock.csv")
    assert len(shared) == 2 * len(files)
    for r in shared:
        assert int(r["tile"]) in (1, 2) and int(r["h"]) == 26
        if r["rank"]:
            assert int(r["top_percent"]) == (100 * int(r["rank"]) <= int(r["cells"]))
    trials = read(HERE / "trials.csv")
    expected = {(r["star"], tile, h, kind, rms) for r in forecasts
                for tile, h in PLACEMENTS for kind, rms in CASES}
    assert len(expected) == len(trials)
    for r in trials:
        expected.remove((r["star"], int(r["tile"]), float(r["h"]), r["model"], float(r["rms"])))
        assert int(r["recovered"]) <= min(int(r["selected"]), int(r["available"]))
    assert [{k: str(v) for k, v in r.items()} for r in summarize(trials)] == read(HERE / "recovery.csv")
    print(len(files), "scans,", len(trials), "receiver tests")
    print(Counter(r["outcome"] for r in test if r["swap"] == "0"))


if __name__ == "__main__":
    main()
