"""Populate scratch from the exact published data ledgers, without changing outputs."""
import csv
import hashlib

import archive
import gate
import windows
from study import OUTPUTS


def refill():
    archive.pin("results.json", OUTPUTS)
    archive.pin("forecast_lock.json", windows.FROZEN)
    archive.pin("first.json", windows.FIRST)
    gate.check()
    for name in ("headers.csv", "filter.csv", "A_ranges.csv", "B_ranges.csv", "C_ranges.csv"):
        with (archive.HERE/name).open() as fp:
            rows = list(csv.DictReader(fp))
        jobs = [tuple(int(r[k]) for k in ("file", "first", "count")) for r in rows]
        if name == "headers.csv":
            assert jobs == [archive.headjob(i) for i in range(archive.BLOCKS)]
        elif name == "filter.csv":
            assert jobs == gate.jobs()
        else:
            assert jobs == windows.joblist(windows.outline(name[0]))
        archive.prefetch(jobs)
        for job, row in zip(jobs, rows, strict=True):
            assert hashlib.sha256(archive.get(job)).hexdigest() == row["sha256"]
        print(name, len(rows), "verified")


if __name__ == "__main__":
    refill()
