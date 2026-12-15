"""Offline reproduction of the published bit panels and their printed labels."""
import argparse
import json

import numpy as np

from extract import HERE, read_pdf, recover, require

# Transcribed from the red, blue and purple numbers on pp. 5 and 6.
ERRORS = {
    "fig2b": [171, 212, 56],
    "fig2d": [48, 88, 18],
    "fig2f": [44, 102, 9],
    "fig2h": [48, 101, 52],
    "fig3b": [86, 75, 12],
}


def compare(stored, computed, what):
    require(set(stored) == set(computed), f"{what} key mismatch")
    for key, array in computed.items():
        require(stored[key].dtype == array.dtype and np.array_equal(stored[key], array),
                f"{what} mismatch in {key}")


def check_decisions(arrays):
    require(arrays["channels"].tolist() == ["original", "transmitter", "receiver", "difference"],
            "Unexpected column labels")
    for panel, expected in ERRORS.items():
        decisions = arrays[panel]
        n = 791 if panel == "fig2b" else 191
        require(decisions.shape == (n, 4) and decisions.dtype == np.uint8 and decisions.max() == 1,
                f"Bad decisions in {panel}")
        errors = (decisions[:, 1:] != decisions[:, :1]).sum(axis=0)
        require(errors.tolist() == expected, f"Printed errors disagree in {panel}")
        word, ones, total = (100, 44, 84) if panel == "fig3b" else (50, 11, 176 if n == 791 else 44)
        original = decisions[:, 0]
        require(original[:word].sum() == ones and original.sum() == total and
                np.array_equal(original[word:], original[:-word]), f"Message mismatch in {panel}")

    # Preserve the discrepancies described in sources.md instead of splicing traces.
    for key, start, global_delta, cross_delta in (
            ("fig2d", 0, [0, 12, 51, 6], [0, 0, 73, 54]),
            ("fig2f", 400, [0, 66, 90, 22], [0, 68, 63, 53])):
        for other, expected in [(arrays["fig2b"][start:start + 191], global_delta),
                                (arrays["fig2h"], cross_delta)]:
            require((arrays[key] != other).sum(axis=0).tolist() == expected,
                    f"Cross-panel discrepancy changed for {key}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--raw", action="store_true", help="Also parse the local source PDF with pypdf.")
    args = parser.parse_args()
    with np.load(HERE / "paths.npz", allow_pickle=False) as paths:
        if args.raw:
            compare(paths, read_pdf(), "source PDF paths")
        arrays, audit = recover(paths)
    compare_audit = json.loads((HERE / "audit.json").read_text(encoding="utf-8"))
    require(audit == compare_audit, "Audit mismatch")
    with np.load(HERE / "decisions.npz", allow_pickle=False) as saved:
        compare(saved, arrays, "decisions")
    check_decisions(arrays)
    print("Verified 20 tracks, 6,220 decisions, all 15 printed error counts and panel overlaps."
          + (" Source PDF verified." if args.raw else ""))


if __name__ == "__main__":
    main()
