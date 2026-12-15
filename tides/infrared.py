"""Fold WISE scans at the velocity clock and stress-test leakage of the double wave."""

import numpy as np
import pandas as pd

from observe import LABELS, angle, design, rotate, save
from passbands import PERIOD, T0
from retrieve import PARENT
from roche import Binary, shape, synthesize, terms


def combine(d):
    rows = []
    for _, g in d.groupby("scan_id"):
        w = 1 / g.error**2
        rows.append(
            (
                np.average(g.bjd, weights=w),
                np.average(g.relative, weights=w),
                w.sum() ** -0.5,
            )
        )
    return np.array(sorted(rows)).T


def fit(t, y, err, count):
    X = np.column_stack([np.ones(len(t)), design(t, count)])
    A = X / err[:, None]
    b = np.linalg.lstsq(A, y / err, rcond=None)[0]
    assert b[0] > 0
    q = np.sum(((y - X @ b) / err) ** 2) / (len(t) - len(b))
    frac = b[1:] / b[0]
    J = np.column_stack([-frac, np.eye(len(frac))]) / b[0]
    cov = (J @ np.linalg.inv(A.T @ A) @ J.T) * max(1.0, q)
    return 1.0e6 * frac, 1.0e6 * np.sqrt(np.diag(cov)), b[0], q


def rotation(clock, mid):
    return (
        2
        * np.pi
        * (
            (mid - clock.epoch.to_numpy()) / clock.period.to_numpy()
            - (mid - T0) / PERIOD
        )
    )


def report(d, clock):
    keys = LABELS[:4]
    summary = []
    for (name, k), sub in d.groupby(["source", "terms"]):
        rng = np.random.default_rng(51566 + k)
        assert len(sub) == 21
        coeff = sub[keys[: 2 * k]].to_numpy()
        rotated = np.stack(
            [
                rotate(np.tile(c, (len(clock), 1)), rotation(clock, mid))
                for c, mid in zip(coeff, sub.mid, strict=True)
            ],
            axis=1,
        )
        w = rng.multinomial(len(sub), np.ones(len(sub)) / len(sub), size=len(clock))
        sample = np.einsum("ib,ibk->ik", w, rotated) / len(sub)
        avg = coeff.mean(axis=0)
        row = {"source": name, "terms": k, "visits": len(sub), "scans": sub.scans.sum()}
        for j, key in enumerate(keys[: 2 * k]):
            row[key] = avg[j]
            row["sd_" + key] = sample[:, j].std()
            row["lo_" + key], row["hi_" + key] = np.quantile(
                sample[:, j], [0.025, 0.975]
            )
            if name == "LHS1817":
                row["model_" + key] = sub["model_" + key].mean()
        row["amp1"] = np.linalg.norm(avg[:2])
        summary.append(row)
    data = pd.DataFrame(summary)
    save(data, "later.csv")
    print(data.round(1).to_string(index=False))


def main():
    early = pd.read_csv(PARENT / "phase/wise.csv").query("quality and band==2")
    later = pd.read_csv(PARENT / "phase/neowise.csv").query("band==2")
    clock = pd.read_csv(PARENT / "epoch/rv.csv.gz")
    tmods = {}
    for name, b in [("model", Binary()), ("larger", Binary(radius=0.32))]:
        tmods[name] = terms(b, "W2", shape(b), shape(b, companion=True))
    for label, groups in [
        ("cryo", early.groupby(["source", "run"])),
        ("neo", later.groupby(["source", "season"])),
    ]:
        rows = []
        for (src, season), g in groups:
            t, y, e = combine(g)
            for k in (1, 2):
                c, unc, flux, chi = fit(t, y, e, k)
                row = {
                    "source": src,
                    "season": season,
                    "terms": k,
                    "frames": len(g),
                    "scans": len(t),
                    "mid": np.mean(t),
                    "mean_flux": flux,
                    "chi_sq_reduced": chi,
                    "amp1": np.linalg.norm(c[:2]),
                    "phase1": np.arctan2(c[1], c[0]) / (2 * np.pi),
                }
                for key, val, err in zip(LABELS[: 2 * k], c, unc, strict=True):
                    row[key] = val
                    row["err_" + key] = err
                if src == "LHS1817":
                    for model, binary in tmods.items():
                        stellar = synthesize(binary, angle(t))
                        cm, _, _, _ = fit(t, stellar, e, k)
                        for key, val in zip(LABELS[: 2 * k], cm, strict=True):
                            row[model + "_" + key] = val
                        row[model + "_amp1"] = np.linalg.norm(cm[:2])
                        row[model + "_residual1"] = np.linalg.norm(c[:2] - cm[:2])
                rows.append(row)
        df = pd.DataFrame(rows)
        save(df, label + ".csv")
        if label == "neo":
            report(df, clock)
        else:
            print(df.query("source=='LHS1817'").round(3).to_string(index=False))
            print(
                df.query("terms==1")[
                    ["source", "season", "C1", "S1", "amp1", "err_C1", "err_S1"]
                ]
                .round(1)
                .to_string(index=False)
            )


if __name__ == "__main__":
    main()
