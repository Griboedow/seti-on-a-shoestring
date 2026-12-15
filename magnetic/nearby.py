"""Separate descriptive comparison to the other three UV-confirmed nearby PCEBs."""
import argparse
import pandas as pd
from sample import ROOT, GAIA, download
from retrieve import SURVEYS, wise, reduce_frames, scans, preload

# O'Brien et al. (2026), Table 1. DR3 identifiers cross-checked in SIMBAD.
INPUT = [
    ("G 203-47", "1355264565043431040", 14.909777),
    ("GJ 207.1", "3223516063958808064", .60417356),
    ("Wolf 1130", "2185710338703934976", .4966),
]


def positions():
    d = pd.DataFrame(INPUT, columns=["name", "source_id", "period_d"])
    query = ("SELECT source_id,ra,dec,parallax,parallax_error,pmra,pmdec,"
             "phot_g_mean_mag,bp_rp,ruwe FROM gaiadr3.gaia_source WHERE source_id IN ("
             + ",".join(d.source_id) + ")")
    f = download("gaia_nearby.csv", GAIA, query, b"source_id,")
    d = d.merge(pd.read_csv(f, dtype={"source_id":str}), on="source_id")
    assert len(d) == 3
    d["group"] = "nearby"
    d.to_csv(ROOT / "nearby.csv", index=False, float_format="%.13g")
    return d


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--positions-only", action="store_true")
    args = parser.parse_args()
    d = positions()
    if args.positions_only:
        print(d.to_string(index=False))
        return
    log, records = [], []
    for mode in SURVEYS:
        preload(mode, d)
        raw = []
        for s in d.itertuples():
            rows, info = wise(mode, s)
            if len(rows):
                raw.append(rows)
            log.append(info)
        if not raw:
            continue
        frames, zeros = reduce_frames(pd.concat(raw, ignore_index=True), mode)
        print(zeros.to_string(index=False))
        frames.to_csv(ROOT / "cache" / f"nearby_{mode}.csv", index=False, float_format="%.15g")
        records.append(scans(frames))
    pd.concat(records).to_csv(ROOT / "scans_nearby.csv", index=False, float_format="%.15g")
    pd.DataFrame(log).to_csv(ROOT / "downloads_nearby.csv", index=False)


if __name__ == "__main__":
    main()
