"""Recover signed TESS orbital harmonics, following forecast.md."""

import hashlib

import numpy as np
import pandas as pd
from astropy.io import fits

from passbands import PERIOD, T0
from retrieve import PARENT, ROOT, SCR, get

SEASONS = {"19+20": [19, 20], "59+60": [59, 60], "73": [73]}
LABELS = [f"{l}{n}" for n in range(1, 5) for l in "CS"]
CONFIG = {
    "standard": {},
    "SAP": {"product": "SAP"},
    "1day": {"days": 1.0},
    "3day": {"days": 3.0},
    "8terms": {"terms": 8},
    "8MAD": {"clip": 8.0},
}


def save(frame, name):
    frame.to_csv(ROOT / name, index=False, lineterminator="\n", float_format="%.11g")


def load():
    a = pd.read_csv(PARENT / "phase/archive.csv")
    b = pd.read_csv(PARENT / "epoch/tess.csv").iloc[0].to_dict()
    b["name"] = "s73.fits"
    entries = [*a[a.name.str.endswith("-s_lc.fits")].to_dict("records"), b]
    assert len(entries) == 5
    for item in entries:
        name = item["name"]
        file = PARENT / ("epoch" if name == "s73.fits" else "phase") / "scratch" / name
        if not file.exists():
            get(name, item["url"], signature=b"SIMPLE")
            file = SCR / name
        assert hashlib.sha256(file.read_bytes()).hexdigest() == item["sha256"]
        with fits.open(file, memmap=False) as ff:
            a, h = ff[0].header, ff[1].header
            sector = a["SECTOR"]
            assert a["TICID"] == 71038757 and h["TIMESYS"] == "TDB"
            d = ff[1].data
            t = d["TIME"].astype(float) + h["BJDREFI"] + h.get("BJDREFF", 0.0)
            exposure = 200 if sector == 73 else 120
            assert np.isclose(np.nanmedian(np.diff(t)) * 86400, exposure, atol=0.1)
            mask = (d["QUALITY"] == 0) & np.isfinite(t)
            raw = {
                product: d[product + "_FLUX"][mask].astype(float)
                for product in ["SAP", "PDCSAP"]
            }
            yield sector, t[mask], raw, exposure, h["CROWDSAP"]


def angle(t):
    return 2 * np.pi * (((t - T0) / PERIOD) % 1)


def design(t, terms, exposure=0):
    theta = angle(t)
    return np.column_stack(
        [
            np.sinc(k * exposure / (86400 * PERIOD)) * f(k * theta)
            for k in range(1, terms + 1)
            for f in (np.cos, np.sin)
        ]
    )


def normal_blocks(group, t, X, y, keep):
    # Eliminate a separate intercept and linear trend in each block. This
    # retains the actual sampling matrix for pairs bootstrap of whole blocks.
    Z = np.zeros_like(X)
    b = np.zeros_like(y)
    H = []
    for j in np.unique(group[keep]):
        use = keep & (group == j)
        if use.sum() < 3:
            continue
        tx = t[use] - np.mean(t[use])
        W = np.column_stack([np.ones(len(tx)), tx])
        both = np.column_stack([X[use], y[use]])
        res = both - W @ np.linalg.lstsq(W, both, rcond=None)[0]
        Z[use], b[use] = res[:, :-1], res[:, -1]
        H.append(res[:, :-1].T @ res)
    return Z, b, np.array(H)


def rotate(coeff, delta):
    # theta_new=theta_old+delta. For cos(theta_old), the sine coefficient
    # in the new basis is +sin(delta). The clock draw is common to all sectors.
    v = coeff[:, ::2] + 1j * coeff[:, 1::2]
    v *= np.exp(1j * delta[:, None] * np.arange(1, v.shape[1] + 1))
    return np.stack((v.real, v.imag), axis=-1).reshape(coeff.shape)


def run(
    sector,
    t,
    raw,
    exposure,
    crowding,
    draws,
    product="PDCSAP",
    days=2.0,
    terms=4,
    clip=5.0,
    inject=None,
):
    use = np.isfinite(raw[product])
    t, f = t[use], raw[product][use]
    if product == "SAP":
        assert 0 < crowding <= 1.0
    y = (f / np.median(f) - 1.0) * 1.0e6 / (crowding if product == "SAP" else 1.0)
    groups = np.floor((t - t.min()) / days).astype(int)
    X = design(t, terms, exposure)
    if inject is not None:
        y += X[:, 4:6] @ inject
    keep = np.ones(len(t), bool)
    for it in range(6):
        Z, b, H = normal_blocks(groups, t, X, y, keep)
        a = np.linalg.lstsq(Z[keep], b[keep], rcond=None)[0]
        residual = b - Z @ a
        center = np.median(residual[keep])
        mad = 1.4826 * np.median(abs(residual[keep] - center))
        new = keep & (abs(residual - center) <= mad * clip)
        if it == 5 or np.array_equal(new, keep):
            break
        keep = new

    mid = (t.max() + t.min()) / 2
    info = {
        "sector": sector,
        "good": len(t),
        "used": keep.sum(),
        "start": t.min(),
        "end": t.max(),
        "blocks": len(H),
        "crowding": crowding,
        "mad_ppm": mad,
    }
    # Bootstrap is needed only for the principal reduction.
    boots = None
    if draws is not None:
        rng = np.random.default_rng(51560 + sector)
        w = rng.multinomial(len(H), np.ones(len(H)) / len(H), size=len(draws))
        blocks = np.einsum("ib,bjk->ijk", w, H)
        sample = np.linalg.solve(blocks[:, :, :-1], blocks[:, :, -1:])
        phase_shift = (
            2
            * np.pi
            * (
                (mid - draws.epoch.to_numpy()) / draws.period.to_numpy()
                - (mid - T0) / PERIOD
            )
        )
        boots = rotate(sample[:, :, 0], phase_shift)
        info["clock_sd_cycles"] = phase_shift.std() / (2 * np.pi)
        # Keep conditional errors for comparison with the rotated coefficients.
        for key, val in zip(LABELS, sample[:, :, 0].std(axis=0), strict=True):
            info["fixed_sd_" + key] = val
    return info, a[:8], boots


def summary(coeffs, draws=None):
    result = dict(zip(LABELS, coeffs, strict=True))
    for j, (c, s) in enumerate(np.array(coeffs).reshape(-1, 2), 1):
        result["amp" + str(j)] = np.hypot(c, s)
        result["peak" + str(j)] = (np.arctan2(s, c) / (2 * np.pi) % 1) / j
    if draws is not None:
        for suf, stat in zip(
            ["lo", "hi", "sd"],
            [*np.quantile(draws, [0.025, 0.975], axis=0), draws.std(axis=0)],
            strict=True,
        ):
            result.update({k + "_" + suf: v for k, v in zip(LABELS, stat, strict=True)})
    return result


def season_stats(coefs, draws=None):
    a = {
        label: np.mean([coefs[j] for j in ids], axis=0)
        for label, ids in SEASONS.items()
    }
    a["mean"] = np.mean(list(a.values()), axis=0)
    if draws is None:
        return {key: summary(value) for key, value in a.items()}
    samples = {
        label: np.mean([draws[j] for j in ids], axis=0)
        for label, ids in SEASONS.items()
    }
    samples["mean"] = np.mean(list(samples.values()), axis=0)
    return {key: summary(value, samples[key]) for key, value in a.items()}


def evaluate(d):
    primary = d.query("variant=='standard' and season!='mean'")
    check = d.query("variant=='SAP' and season!='mean'")
    avg = d.query("variant=='standard' and season=='mean'").iloc[0]
    assert len(primary) == len(check) == 3
    criteria = {
        "negative_PDCSAP": (primary.C3 < 0).all(),
        "negative_SAP": (check.C3 < 0).all(),
        "mean_in_range": -150 <= avg.C3 <= -25,
        "two_upper_limits": (primary.C3_hi < 0).sum() >= 2,
        "two_sine_checks": (primary.S3.abs() <= primary.C3.abs()).sum() >= 2,
    }
    return pd.DataFrame([dict(**criteria, consistent=all(criteria.values()))])


def main():
    draws = pd.read_csv(PARENT / "epoch/rv.csv.gz")
    assert len(draws) == 4096 and draws.converged.all()
    model = (
        pd.read_csv(ROOT / "models_orbit.csv")
        .query("case=='adopted' and band=='TESS'")
        .iloc[0]
    )
    inject = model[["C3", "S3"]].to_numpy(dtype=float)
    allrows = []
    seas = []
    checks = []
    files = list(load())
    for name, args in CONFIG.items():
        coefs = {}
        sims = {}
        for inputs in files:
            j = inputs[0]
            info, coefs[j], sims[j] = run(
                *inputs, draws if name == "standard" else None, **args
            )
            if name == "standard":
                _, add, _ = run(*inputs, None, inject=inject)
                delta = add - coefs[j]
                checks.append(
                    {
                        "sector": j,
                        "in_C3": inject[0],
                        "in_S3": inject[1],
                        "out_C3": delta[4],
                        "out_S3": delta[5],
                        "max_other": np.max(abs(delta[[0, 1, 2, 3, 6, 7]])),
                    }
                )
            allrows.append(dict(variant=name, **info, **summary(coefs[j], sims[j])))
        values = season_stats(coefs, sims if name == "standard" else None)
        seas.extend(dict(variant=name, season=k, **v) for k, v in values.items())
    tr = pd.DataFrame(allrows)
    sd = pd.DataFrame(seas)
    decision = evaluate(sd)
    save(tr, "sectors.csv")
    save(sd, "seasons.csv")
    save(pd.DataFrame(checks), "response.csv")
    save(decision, "decision.csv")
    print(
        tr.query("variant=='standard'")[
            ["sector", "good", "used", "blocks", "mad_ppm", *LABELS, "C3_lo", "C3_hi"]
        ]
        .round(1)
        .to_string(index=False)
    )
    print(
        sd[["variant", "season", *LABELS, "C3_lo", "C3_hi"]]
        .round(1)
        .to_string(index=False)
    )
    print(decision.to_string(index=False))


if __name__ == "__main__":
    main()
