"""Read the immediate neighbors outside the MLc1 cadence. Same native frequency chunk."""

import hashlib
import sys
import time

import pandas as pd

from fetch import CACHE, ROOT, WIDTH, cached_bytes, remote_h5


def external_metadata(refresh=False):
    if refresh:
        m = pd.read_csv(ROOT.parent / "network" / "scans.csv")
        out = []
        for ix in [1494, 1502]:
            r = m.iloc[ix]
            rec = min(remote_h5.index(r["name"]), key=lambda q: abs(q["mjd"] - r.mjd))
            assert abs(rec["mjd"] - r.mjd) * 86400 < 1.01
            out.append(
                dict(
                    **rec,
                    source_scan=ix,
                    mjd_hit_table=r.mjd,
                    elapsed=round((r.mjd - m.mjd.iloc[1496]) * 86400),
                )
            )
        pd.DataFrame(out).to_csv(ROOT / "external_index.csv", index=False)
    return pd.read_csv(ROOT / "external_index.csv").to_dict("records")


def read_extra(rec, fetch=False):
    hdr = pd.read_csv(ROOT.parent / "ridges" / "headers.csv").iloc[0]
    ix = round((hdr.mid_MHz - hdr.fch1) / hdr.foff)
    center = ix // WIDTH * WIDTH + WIDTH // 2 - 1
    mhz = hdr.fch1 + center * hdr.foff
    limit = min(60_000_000, 425_000_000 - cached_bytes()) if fetch else 0
    f, p, h = remote_h5.cutout(
        rec, mhz, channels=WIDTH, rows=range(16), cache=CACHE, limit=limit
    )
    assert (
        h["source_name"] == rec["source"]
        and abs(h["tstart"] - rec["mjd_hit_table"]) < 1e-8
    )
    assert (h["first_native_index"] + 1) % WIDTH == 0 and f[0] < hdr.mid_MHz < f[-1]
    return f * 1e6, p, h


def main():
    report = []
    for r in external_metadata("--refresh" in sys.argv):
        f, p, h = read_extra(r, True)
        print(r["source"], h["downloaded_bytes"], cached_bytes(), flush=True)
        report.append(
            {
                "source": r["source"],
                "mjd": h["tstart"],
                "first_hz": f[0],
                "last_hz": f[-1],
                "channels": len(f),
                "time_bins": len(p),
                "data_sha256": hashlib.sha256(p.tobytes()).hexdigest(),
            }
        )
        pd.DataFrame(report).to_csv(ROOT / "external_panels.csv", index=False)
        if h["downloaded_bytes"]:
            time.sleep(2)


if __name__ == "__main__":
    main()
