"""Audit the archived selection, gates and injection counts without downloads."""
from collections import Counter
import math

from select_hosts import HERE, PILOT, ROOT, read, schedule
from run import survey


def separation(a, b):
    lon, lat, lon2, lat2 = (math.radians(float(r[k]))
                            for r in (a, b) for k in ("ra_deg", "dec_deg"))
    dot = (math.sin(lat) * math.sin(lat2)
           + math.cos(lat) * math.cos(lat2) * math.cos(lon - lon2))
    return math.degrees(math.acos(max(-1., min(1., dot))))


def main():
    survey.verify_lock()
    targets = list(schedule())
    assert targets == read(HERE / "schedule.csv")
    log = {(r["name"], r["mjd"]): r for r in read(ROOT / "network/scans.csv")}
    scans = [log[r["source"], r["log_mjd"]] for r in targets]
    sep = [separation(a, b) for a, b in zip(scans[::2], scans[1::2], strict=True)]
    files = read(HERE / "archive.csv")
    pilot = read(PILOT / "archive.csv")
    assert len({r["url"] for r in files}) == len(files) == len(targets)
    assert not {r["source"] for r in files}.intersection(r["source"] for r in pilot)
    by_key = {r["key"]: r for r in read(HERE / "manifest.csv")}
    for r, f in zip(targets, files, strict=True):
        assert r["key"] == f["key"] and r["source"] == f["source"]
        assert abs(float(r["log_mjd"]) - float(f["mjd"])) * 86400 < 2.1
        assert f["md5"] == by_key[f["key"]]["md5"]
    seconds = sum(8192 * float(by_key[r["key"]]["dt"]) for r in files[::2])
    print(len(files), "scans,", round(seconds, 3), "s on target, offsets (deg)",
          round(min(sep), 3), "to", round(max(sep), 3))
    forecasts = read(HERE / "forecasts.csv")
    validation = read(HERE / "validation.csv")
    assert [r["star"] for r in forecasts] == [r["star"] for r in targets[::6]]
    for a, b in zip(forecasts, validation, strict=True):
        assert a["star"] == b["star"] and a["mode"] == b["mode"] == "quantized"
        assert int(b["pairs"]) == 2
        if not b["support"]:
            assert b["outcome"] == ("missing cell" if a["tile"] else "no forecast")
            continue
        passed = (float(b["target_score"]) > 0 and int(b["support"]) == 2
                  and int(b["contrast_rank"]) == int(b["target_rank"]) == 1
                  and int(b["comparison_rank"]) > 5)
        expected = "coverage" if int(b["eligible"]) < 120 else "pass" if passed else "failed"
        assert b["outcome"] == expected
    print(Counter(r["outcome"] for r in validation))
    trials = read(HERE / "injections.csv")
    totals = read(HERE / "sensitivity.csv")
    assert [r["star"] for r in totals] == ["all"] + [r["star"] for r in forecasts]
    for row in totals:
        rows = [r for r in trials if row["star"] in ("all", r["star"])]
        assert len(rows) == int(row["trials"]) == (len(validation) if row["star"] == "all" else 1) * 32
        for r in rows:
            assert r["model"] == "tent" and float(r["rms"]) == 1
            assert int(r["lag"]) == (8, 16, 32, 64)[int(r["tile"]) % 4]
            assert int(r["recovered"]) <= min(int(r["eligible"]), int(r["selected"]))
        for k in ("eligible", "selected", "recovered", "unrelated_pass"):
            assert sum(int(r[k]) for r in rows) == int(row[k])
    print(totals[0])


if __name__ == "__main__":
    main()
