"""Post-trial inspection of clock aliases and the simulated timing cost."""
import numpy as np
import pandas as pd
from sources import HERE, STARS, table
from grid import panel, fit, score, SC, TAU, codes
from injections import embed, TRIALS
from validation import surrogates, REPS


def exposure_lock(data):
    # A pulse time snapped to a cadence has integer exposure index. Evaluate
    # each split separately, before averaging lags across sampling instants.
    phase = data.phase[:, None]+data.timing[:, :2]/SC
    return abs(np.exp(1j*TAU*phase).mean(axis=0)).mean()


def weak_signal(frames):
    # After seeing the sensitivity curve, identify which measurements lose the
    # 96-second injections. Force a decision even on rejected synthetic trials.
    kic = 6186029
    data = {s: panel(f, kic) for s, f in frames.items()}
    rows = []
    for step in (48, 96, 192):
        for rep in range(TRIALS):
            rng = np.random.default_rng([90217, kic, rep])
            for s, inp in data.items():
                sample, bits = embed(inp, step, "binary", s, rng)
                if s == "A":
                    d, theta = fit(sample)
                q = score(sample, d, theta)
                labels = codes(sample.intervals()[:, :2].mean(axis=1), d, theta)
                rows.append(dict(spacing_s=step, repetition=rep, stage=s, fitted_s=d,
                                 projected=q["projected"], slow=q["slow"], passed=q["passed"],
                                 bits=len(bits), forced_errors=int((labels % 2 != bits).sum())))
    return pd.DataFrame(rows)


def diagnostics():
    frames = {s: pd.read_csv(HERE/(s+"_cycles.csv")) for s in "ABC"}
    clock, cost = [], []
    references = {}
    rng_null = np.random.default_rng(12871)
    for kic in sorted(STARS):
        data = {s: panel(f, kic) for s, f in frames.items()}
        for mode in ("original", "cadence", "binary", "nearest"):
            rng = np.random.default_rng([90217, kic, 0])
            for s, inp in data.items():
                sample = inp if mode == "original" else embed(inp, 192, mode, s, rng)[0]
                if s == "A":
                    d, theta = fit(sample)
                result = score(sample, d, theta)
                if s in ("B", "C"):
                    references[kic, mode, s] = surrogates(sample, d, theta, rng_null)
                clock.append(dict(kic=kic, mode=mode, stage=s, spacing_s=d, cadence_steps=SC/d,
                                  exposure_lock=exposure_lock(sample), projected=result["projected"],
                                  passed=result["passed"]))
        for mode in ("binary", "nearest"):
            for d in (48, 192):
                corrections, raw, changed = [], [], []
                for rep in range(TRIALS):
                    rng = np.random.default_rng([54271, kic, rep])
                    for s, inp in data.items():
                        change = embed(inp, d, mode, s, rng, return_shift=True)
                        idx = inp.pairs
                        x = inp.intervals()[:, :2].mean(axis=1)
                        corrections.extend(change[idx])
                        raw.extend(x)
                        changed.extend(x+change[idx]-change[idx-1])
                def mad(x):
                    x = np.asarray(x)
                    return np.median(abs(x-np.median(x)))
                cost.append(dict(kic=kic, mode=mode, spacing_s=d, trials=TRIALS,
                                 rms_shift_s=np.sqrt(np.mean(np.square(corrections))),
                                 max_shift_s=np.max(abs(np.asarray(corrections))),
                                 natural_mad_s=mad(raw), shifted_mad_s=mad(changed),
                                 natural_width_s=np.ptp(np.quantile(raw, [.05, .95])),
                                 shifted_width_s=np.ptp(np.quantile(changed, [.05, .95]))))
    readout = pd.DataFrame(clock)
    extra = []
    for mode in ("cadence", "binary", "nearest"):
        largest = np.max([np.minimum(references[k, mode, "B"], references[k, mode, "C"])
                          for k in sorted(STARS)], axis=0)
        for kic in sorted(STARS):
            rows = readout[(readout.kic == kic) & (readout["mode"] == mode)]
            weaker = rows[rows.stage != "A"].projected.min()
            p = (1+(largest >= weaker).sum())/(1+REPS)
            extra.append(dict(kic=kic, mode=mode, min_validation=weaker,
                              p_family=p, accepted=bool(rows.passed.all() and p <= .01)))
    return {"readout": readout, "cost": pd.DataFrame(cost), "counterexamples": pd.DataFrame(extra),
            "weak_signal": weak_signal(frames)}


if __name__ == "__main__":
    for key, frame in diagnostics().items():
        print(table(frame, key).round(4).to_string(index=False))
