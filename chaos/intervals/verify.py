"""Audit the fixed pulse timing search and exercise known timing laws offline."""
from collections import Counter
import hashlib

import numpy as np

from recovery import CASES, arrivals
from screen import (HERE, SCALES, decision, groups, locked, read, select, window)


def checks():
    for s in SCALES:
        for mode in ("coded", "periodic", "shuffled"):
            x = np.zeros(2048)
            x[arrivals(s, [290, s], mode)] = 8
            n, hits = window(x, (123, s))
            assert n >= 14
            if mode == "coded":
                assert hits[SCALES.index(s)] == n - 2 and np.count_nonzero(hits) == 1
            else:
                assert not hits.any()
    valid = np.ones((6, 32), bool)
    m = np.zeros((6, 32, len(SCALES)), int)
    m[::2, 4, 3] = 2
    m[0, 5, 2] = 2
    h = m * 40
    assert select(valid, m, h) == (4, 3)
    h[0, 5, 2] += 1
    assert select(valid, m, h) == (5, 2)
    assert decision(valid[2:], m[2:], (5, 2)) == "failed"
    assert decision(valid[2:], m[2:], (4, 3)) == "pass"
    m[5, 4, 3] = 1
    assert decision(valid[2:], m[2:], (4, 3)) == "failed"
    valid[3, 4] = False
    assert decision(valid[2:], m[2:], (4, 3)) == "coverage"


def audit():
    locked()
    scans = read("discovery.csv") + read("later.csv")
    f, v, trials = read("forecasts.csv"), read("validation.csv"), read("injections.csv")
    by_key = {r["key"]: r for r in scans}
    assert len(scans) == len(by_key) == 168 and len(f) == len(v) == 28
    assert len({r["target"] for r in v}) == 20
    for i, star, base, headers in groups():
        masks = []
        for j, hdr in enumerate(headers):
            row = by_key[hdr["key"]]
            assert (int(row["sequence"]), row["target"], int(row["scan"])) == (i, star, j)
            assert row["direction"] == ("OFF" if j % 2 else "ON")
            assert 0 <= int(row["trains"]) <= int(row["usable"]) <= 128
            assert int(row["peaks"]) >= 14 * int(row["trains"])
            assert int(row["matches"]) == 0 and int(row["repeat_cells"]) == 0
            assert len(bytes.fromhex(row["reduction_sha256"])) == 32
            masks.append(int(row["tile_mask"], 16))
        assert f[i]["target"] == v[i]["target"] == star
        assert f[i]["first_key"] == v[i]["first_key"] == headers[0]["key"]
        assert not f[i]["tile"] and not f[i]["scale"] and v[i]["outcome"] == "no forecast"
        assert int(f[i]["eligible"]) == (masks[0] & masks[1]).bit_count()
        joint = int(np.bitwise_and.reduce(masks))
        assert int(v[i]["all_scan_mask"], 16) == joint and int(v[i]["eligible"]) == joint.bit_count()
    seen = set()
    for r in trials:
        i, j, s, t = map(int, (r["sequence"], r["trial"], r["scale"], r["tile"]))
        case = r["mode"], float(r["rms"])
        assert 0 <= i < len(v) and 0 <= j < 10 and case in CASES
        assert r["target"] == v[i]["target"] and (i, j, case) not in seen
        seen.add((i, j, case))
        assert t == (11*i + 7*j) % 32 and s == SCALES[j % 5]
        assert int(r["covered"]) == ((int(v[i]["all_scan_mask"], 16) >> t) & 1)
        assert int(r["recovered"]) == int(r["passed"]) * int(r["picked"]) <= int(r["covered"])
    assert len(seen) == len(v)*10*len(CASES)
    outputs = {
        "later.csv": "1be50c5221cd630549c472da074f32832065088d597cab4ebf32aee5f2c336b3",
        "validation.csv": "11fd8b9e232cf8294a514f1f8d58c16f747e54f46aba804c8e433edb818e9085",
        "injections.csv": "2f984ad4de9bd175183c2e22938da3bb689264bbeb30f683a6c4874d64a48abd",
    }
    for name, digest in outputs.items():
        content = (HERE / name).read_bytes().replace(b"\r\n", b"\n")
        assert hashlib.sha256(content).hexdigest() == digest
    for direction in ("ON", "OFF"):
        subset = [r for r in scans if r["direction"] == direction]
        print(direction, {k: sum(int(r[k]) for r in subset)
                          for k in ("usable", "peaks", "trains", "matches")})
    print("All-scan tiles", sum(int(r["eligible"]) for r in v))
    print("Recovered", Counter((r["mode"], r["rms"]) for r in trials if int(r["recovered"])))


if __name__ == "__main__":
    checks()
    audit()
