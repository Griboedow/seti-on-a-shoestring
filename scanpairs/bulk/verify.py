"""Compare the extracted columns to original ESA DataLink FITS by transit ID."""
import argparse
import csv
import io
import time
import zipfile

from astropy.io import fits
import numpy as np
import requests

from retrieve import HERE, SCR, PRODUCTS


def original(source, product, allow):
    filename = f"{source}_{product}.fits"
    path = SCR / ("datalink_" + filename)
    if path.exists():
        return path
    parent = HERE.parent / "scratch" / filename
    if parent.exists() and len(fits.getdata(parent, 1, memmap=False).names) > len(PRODUCTS[product][2]):
        return parent
    if not allow:
        return
    q = dict(VALID_DATA="false", ID=str(source), RELEASE="Gaia DR4", DATA_STRUCTURE="DATAMODEL_GAIA",
             FORMAT="fits", RETRIEVAL_TYPE=product, USE_ZIP_ALWAYS="true")
    time.sleep(2)
    with requests.get("https://gea.esac.esa.int/data-server/data", params=q, timeout=(15, 165), stream=True) as resp:
        resp.raise_for_status()
        b = resp.raw.read(10_000_000, decode_content=True)
        assert len(b) < 10_000_000
    if b[:2] == b"PK":
        with zipfile.ZipFile(io.BytesIO(b)) as archive:
            names = [name for name in archive.namelist() if name.lower().endswith(".fits")]
            assert len(names) == 1
            b = archive.read(names[0])
    rows = fits.getdata(io.BytesIO(b), 1, memmap=False)
    assert set(map(int, rows["source_id"])) == {source}
    path.write_bytes(b)
    return path


def verify(pair, source, product, other):
    primary = fits.getdata(SCR / f"{source}_{product}.fits", 1, memmap=False)
    original = fits.getdata(other, 1, memmap=False)
    a, b = [np.argsort(data["transit_id"], kind="stable") for data in (primary, original)]
    assert len(a) == len(b) and len(np.unique(primary["transit_id"])) == len(a)
    for name in PRODUCTS[product][2]:
        x, y = primary[name][a], original[name][b]
        if name == "scan_pos_angle":
            y = np.array([np.array(row, dtype=float) for row in y])
        assert x.shape == y.shape, (name, x.shape, y.shape)
        match = np.array_equal(x, y, equal_nan=True)
        if not match:
            mask = np.isfinite(x) & np.isfinite(y)
            print("Mismatch", name, "max_abs", np.max(np.abs(x[mask]-y[mask]), initial=0.),
                  "missing", np.sum(~np.isfinite(x)), np.sum(~np.isfinite(y)), flush=True)
            raise AssertionError(f"Value mismatch for pair {pair}, {product}, {name}")
    print("Exact match", pair, product, len(a), flush=True)
    return dict(pair=pair, source_id=source, product=product, rows=len(a),
                columns=len(PRODUCTS[product][2]), equal_including_missing=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--fetch", nargs="+", type=int, default=[], help="Request missing DataLink FITS for these pairs")
    args = parser.parse_args()
    with (HERE.parent / "systems.csv").open(encoding="utf-8-sig") as f:
        ids = {int(r["pair"]): int(r["dr42"]) for r in csv.DictReader(f)}
    assert set(args.fetch) <= set(ids)
    records, failed = [], []
    for pair, source in ids.items():
        for product in PRODUCTS:
            if not (SCR / f"{source}_{product}.fits").exists():
                continue
            try:
                other = original(source, product, pair in args.fetch)
            except (requests.RequestException, OSError) as exc:
                print("Unavailable", pair, product, type(exc).__name__, flush=True)
                failed.append((pair, product))
                continue
            if other:
                records.append(verify(pair, source, product, other))
    if records:
        with (SCR / "verified.csv").open("w", encoding="utf-8", newline="") as f:
            writer = csv.DictWriter(f, fieldnames=records[0])
            writer.writeheader()
            writer.writerows(records)
    print("Checked", len(records), "Unavailable", failed, flush=True)
    if failed:
        raise RuntimeError("One or more requested DataLink products could not be verified")


if __name__ == "__main__":
    main()
