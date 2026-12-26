"""Extract the fixed-band observation flags, clock and sample metadata."""

import csv
import gzip
import io
import sys
from datetime import datetime
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from fetch import source


def extract():
    stars = source(
        23875628,
        "stars.dat",
        "be96f1750269b52840e9d27de6f2b0e68010645baf155906b7672046b2868aaa",
    )
    tars = source(
        23875628,
        "SRSC_TARS.csv",
        "22bd2947ce1b0e4112102f055d21ee25fbcce1cadf466098bc971aee1b7dab82",
    )
    radio = source(
        23875628,
        "radio.dat",
        "35d47d600cc0fba57ddc5aa864ed7c3590e9c23c64c271d3881cc383ee78db38",
    )
    with tars.open() as f:
        clocks = {r["Identifier"]: r for r in csv.DictReader(f)}
    with stars.open() as f:
        single = {r[:10]: float(r[70:88]) for r in f if float(r[421:424]) == 0}
    out = []
    with radio.open() as f:
        for i, row in enumerate(f, 1):
            ident = row[:10]
            if (
                ident not in single
                or ident not in clocks
                or row[552:571].strip() != "ASKAP"
            ):
                continue
            if row[346:353].strip() != "887.5":
                continue
            t = clocks[ident]
            p, dp = float(t["adopted_period"]), float(t["adopted_period_unc"])
            if not (p > 0 and dp > 0):
                continue
            duration = float(row[280:289])
            if not 600 <= duration <= 1000:
                continue
            i_flag, v_flag = (
                row[sl].strip().lower() for sl in [slice(473, 491), slice(492, 510)]
            )
            if "no measurement" in (i_flag, v_flag):
                continue
            assert all(
                flag.endswith(("detection", "upper limit")) for flag in (i_flag, v_flag)
            )
            start = datetime.fromisoformat(row[256:279].strip())
            seconds = (start - datetime(2020, 1, 1)).total_seconds() + duration / 2
            ambiguous = any(
                t[k] == "True"
                for k in (
                    "flag_multiple_periods",
                    "flag_doubled_period",
                    "flag_possible_binary",
                )
            )
            v = float(row[511:518]) if v_flag.endswith("detection") else 0
            out.append(
                (
                    ident,
                    i,
                    int(single[ident] >= 180),
                    p,
                    dp,
                    int(ambiguous),
                    round(seconds, 3),
                    int(i_flag.endswith("detection")),
                    int(v > 0) - int(v < 0),
                )
            )
    print("Selected", len(out), "of", i, "rows on", len({r[0] for r in out}), "stars")
    assert len({(r[0], r[6]) for r in out}) == len(out)
    with io.StringIO(newline="") as stream:
        w = csv.writer(stream, lineterminator="\n")
        w.writerow(
            [
                "star",
                "radio_row",
                "half",
                "period_d",
                "error_d",
                "ambiguous",
                "midpoint_s",
                "I",
                "V",
            ]
        )
        w.writerows(sorted(out))
        (HERE / "visits.csv.gz").write_bytes(
            gzip.compress(stream.getvalue().encode("ascii"), mtime=0)
        )


if __name__ == "__main__":
    extract()
