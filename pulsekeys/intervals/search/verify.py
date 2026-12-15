"""Audit hidden-state scores, signed ranks, gate exclusion and periodic replicas."""

import csv
import json

import design
import independent
import masked
import numpy as np
import predict
import replica
import survey
from model import contrasts, groups
from survey import HERE


def rows(name):
    with (HERE / name).open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream))


def compare(fresh, stored):
    if isinstance(fresh, dict):
        assert fresh.keys() == stored.keys()
        for key in fresh:
            compare(fresh[key], stored[key])
    elif isinstance(fresh, list):
        assert len(fresh) == len(stored)
        for a, b in zip(fresh, stored):
            compare(a, b)
    elif fresh is None:
        assert stored is None or stored == ""
    elif str(fresh) != str(stored):
        assert np.isclose(float(fresh), float(stored), rtol=1.0e-8, atol=1.0e-10), (
            fresh,
            stored,
        )


def saved(name):
    return json.loads((HERE / name).read_text(encoding="utf-8"))


def audit_sequences():
    independent.self_test()
    compare(design.design(), saved("design.json"))
    fresh, previous, report = survey.run()
    compare(fresh, rows("scores.csv"))
    compare(previous, rows("previous.csv"))
    compare(report, saved("summary.json"))
    all_rows = {r["name"]: r for r in fresh + previous}
    assert len(all_rows) == len(fresh) + len(previous)
    pre = survey.controls()
    for cohort, path in survey.ARCHIVES.items():
        for name, d in survey.intensities(path).items():
            record = all_rows[name]
            assert cohort == record["sample"]
            to_check = [
                (d, 2, 5, "p"),
                (d, 3, 4, "other_p"),
                (survey.filtered(d), 2, 5, "neighbor_p"),
            ]
            if name in pre:
                to_check.append((pre[name], 2, 5, "pre_p"))
            for raw, a, b, field in to_check:
                actual = independent.direct(raw, a, b)
                np.testing.assert_allclose(
                    actual, contrasts(raw, a, b), atol=1.0e-12, rtol=1.0e-12
                )
                if field == "p" or cohort == "new":
                    assert independent.exact(groups(actual)) == record[field], (
                        name,
                        field,
                    )
    print(
        "Recomputed primary and control likelihoods for", len(all_rows), "recordings."
    )


def followup():
    for run, csv_name, report_name in [
        (predict.predict, "predictions.csv", "prediction.json"),
        (
            lambda: replica.run(
                np.load(HERE / "neighbor-mean.npy", allow_pickle=False)
            ),
            "replica.csv",
            "replica.json",
        ),
    ]:
        table, results = run()
        compare(table, rows(csv_name))
        compare(results, saved(report_name))
    kept, starts, period = masked.geometry()
    assert len(kept) == 610 and period > 0
    for start in starts:
        assert not np.any((kept >= start - 16) & (kept < start + 48))
    with np.load(HERE / "masked-input.npz", allow_pickle=False) as archive:
        table, report = masked.run(archive["intensity"])
    compare(table, rows("masked.csv"))
    compare(report, saved("masked.json"))
    for label in ("pre", "post"):
        for signal, field in [
            (label, "original"),
            (label + "_prediction", "predicted"),
            (label + "_residual", "residual"),
        ]:
            x = np.array([r[signal] for r in table])
            v = independent.direct(x)
            assert independent.exact(v) == report[label]["all"][field]["p"]
    print(
        "Reproduced cross-time fits, masked prediction and the no-message simulation."
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions for the audit.")
    audit_sequences()
    followup()
