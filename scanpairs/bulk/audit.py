"""Check the 80 local FITS and record compact provenance for this run."""
import argparse
import csv
import hashlib

import numpy as np
from astropy.io import fits

from retrieve import HERE, SCR, PRODUCTS


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true", help="Replace the reference run manifest")
    args = parser.parse_args()
    with (HERE.parent / "systems.csv").open(encoding="utf-8-sig") as f:
        ids = {int(row["pair"]): int(row["dr42"]) for row in csv.DictReader(f)}
    with (SCR / "retrieval.csv").open(encoding="utf-8") as f:
        results = {(int(row["pair"]), row["product"]): row for row in csv.DictReader(f)}
    assert set(results) == {(i, p) for i in ids for p in PRODUCTS}
    manifest, nmatched = [], 0
    for pair, source in ids.items():
        by_product = []
        for product, (_, _, fields) in PRODUCTS.items():
            entry = results[(pair, product)]
            path = SCR / f"{source}_{product}.fits"
            assert int(entry["source_id"]) == source
            assert hashlib.sha256(path.read_bytes()).hexdigest() == entry["sha256"]
            data = fits.getdata(path, 1, memmap=False)
            assert len(data) == int(entry["rows"]) and data.names == fields
            assert set(data["source_id"]) == {source}
            ids_here = set(data["transit_id"])
            assert len(ids_here) == len(data)
            by_product.append(ids_here)
            if product == "EPOCH_ASTROMETRY":
                assert np.all(np.isnan(data["scan_pos_angle"]) | (abs(data["scan_pos_angle"]) <= 360.))
            manifest.append(entry)
        nmatched += len(set.intersection(*by_product))
    if args.record:
        with (HERE / "ranges.csv").open("w", encoding="utf-8", newline="") as f:
            writer = csv.DictWriter(f, fieldnames=manifest[0], lineterminator="\n")
            writer.writeheader()
            writer.writerows(manifest)
    else:
        with (HERE / "ranges.csv").open(encoding="utf-8") as f:
            reference = list(csv.DictReader(f))
        assert len(reference) == len(manifest)
        for expected, found in zip(reference, manifest):
            for key in ("pair", "source_id", "product", "rows", "parts", "sha256"):
                assert expected[key] == found[key], (found["pair"], found["product"], key)
        print("All products match ranges.csv")
    print("Matched transit IDs", nmatched)
    for product in PRODUCTS:
        r = [m for m in manifest if m["product"] == product]
        print(product, len(r), {k: round(sum(float(m[k]) for m in r), 2)
                                for k in ("files_tested", "requests", "bytes", "seconds", "rows")})


if __name__ == "__main__":
    main()
