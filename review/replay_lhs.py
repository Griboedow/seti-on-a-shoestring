"""Compare a separate LHS 1817 reduction with the published data products."""

from argparse import ArgumentParser
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
TABLES = {
    "phase": ["wise"],
    "floor": ["controls", "target", "fits", "visits", "calibration", "placebos",
              "matched_scans", "matched_sides", "matched_controls"],
    "heatfront/radio": ["peaks", "field", "orbit", "joint"],
}


def compare(base, folder):
    if folder == "floor":
        original = pd.read_csv(ROOT / "floor/files.csv")
        returned = pd.read_csv(base / "floor/files.csv")
        keys = ["run", "query", "rows"]
        pd.testing.assert_frame_equal(original[keys], returned[keys], check_exact=True)
        changed = original.sha256.ne(returned.sha256).sum()
        print(f"Field queries: {returned.rows.sum()} rows, {changed} response digests changed")
    for table in TABLES[folder]:
        rel = Path(folder) / (table + ".csv")
        expected = pd.read_csv(ROOT / rel, dtype={"scan_id": str, "cc_flags": str})
        fresh = pd.read_csv(base / rel, dtype={"scan_id": str, "cc_flags": str})
        pd.testing.assert_frame_equal(expected, fresh, check_exact=False,
                                      rtol=1e-10, atol=1e-10)
        print(f"{rel}: {len(fresh)} rows agree")


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path, help="root of the separate working copy")
    parser.add_argument("folder", choices=TABLES)
    args = parser.parse_args()
    if args.root.resolve() == ROOT:
        parser.error("Use a separate working copy with freshly produced tables")
    compare(args.root, args.folder)
