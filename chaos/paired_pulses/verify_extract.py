"""Verify the publication audit offline. Re-extract locally if the source is cached."""
import argparse
import io
import json

import numpy as np

if __package__:
    from . import extract as e
else:
    import extract as e


def verify_table(table, audit):
    e.require(e.sha(table) == audit["table_sha256"], "Digitized table digest changed")
    e.require(table.splitlines()[0].decode("ascii") == e.HEADER, "Unexpected columns")
    data = np.loadtxt(io.BytesIO(table), delimiter=",", skiprows=1)
    e.require(data.shape == (e.N, 4) and np.isfinite(data).all(), "Incomplete table")
    index, parkes, fast, rejected = data.T
    e.require(np.array_equal(index, np.arange(e.N)), "Out-of-order index")
    e.require(np.isin(rejected, (0, 1)).all() and rejected.sum() == audit["rejected"],
              "Invalid paper mask")
    source = np.column_stack((fast, parkes))
    quantized = np.rint(source / e.STEP) * e.STEP
    e.require(np.max(abs(quantized - source)) <= 5.01e-9, "Values off plotting grid")
    coeff = np.polyfit(fast, parkes, 2)
    e.require(np.allclose(coeff, audit["parkes_from_fast_quadratic"], atol=1e-7, rtol=0),
              "Axis or scale mismatch")


def verify(require_cache=False):
    audit = json.loads(e.AUDIT.read_text(encoding="utf-8"))
    e.require(audit["source_sha256"] == e.SOURCE_SHA and audit["figure_sha256"] == e.FIG_SHA,
              "Provenance mismatch")
    e.require(audit["table_sha256"] ==
              "984f60304f0d3d2cd7ec6a1592820dd703f3e6b649586bf51fd0c82a131ba53f",
              "Table provenance mismatch")
    e.require(audit["rows"] == e.N == audit["accepted"] + audit["rejected"] and
              (audit["accepted"], audit["rejected"]) == (3844, 56), "Row accounting")
    e.require((audit["accepted_sign_matches"], audit["rejected_sign_matches"]) == (3822, 56)
              and 0 <= audit["max_reject_index_error"] < .23
              and 0 <= audit["max_circle_index_error"] < .85, "Chronology checks")
    e.require(0 <= audit["grid_error_pt"] < .002 and 0 <= audit["page_error_pt"] < .003,
              "Figure geometry checks")
    e.require(audit["parkes_from_fast_quadratic"] == [-.0735572, 2.9284172, .0989278],
              "Calibration audit changed")
    if require_cache:
        e.require(e.TABLE.is_file() and e.SOURCE.is_file(), "Run extract.py --fetch first")
    if e.TABLE.is_file():
        verify_table(e.TABLE.read_bytes(), audit)
    if e.SOURCE.is_file():
        table, fresh = e.extract(e.SOURCE.read_bytes())
        e.require(fresh == audit, "Regenerated extraction differs from the audit")
        verify_table(table, audit)
    return audit


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--require-cache", action="store_true", help="Require both local inputs")
    stats = verify(parser.parse_args().require_cache)
    checked = ["aggregate audit"]
    if e.TABLE.is_file():
        checked.append("CSV")
    if e.SOURCE.is_file():
        checked.append("full PDF replay")
    print(f"OK ({', '.join(checked)}): {stats['rows']} rows, {stats['rejected']} flagged.")
