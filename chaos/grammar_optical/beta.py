"""Apply the pre-C stellar control at Beta Pictoris, keeping its A predictor fixed."""
import numpy as np

from model import HERE, MIN, Exposure, apply
from records import bank, csv, lock, panel, read_visit

TIC = 270577175
FREQ = np.array([47.438928, 53.691744, 50.491833, 54.23744, 39.06304, 46.54302,
                 48.91878, 43.52779, 47.28386, 57.45209, 34.76041, 38.12911])
AMP = np.array([1.048, 1.048, .940, .568, .442, .414, .230, .217, .175, .163, .143, .133])
OFFSETS = [0., -.73, -.37, .37, .73]


def project(t, flux, frequencies):
    angle = t[:, None]*(2*np.pi*frequencies)
    x = np.column_stack((np.ones(len(t)), np.sin(angle), np.cos(angle)))
    coef = np.linalg.lstsq(x, flux.T, rcond=None)[0]
    prediction = (x @ coef).T
    residual = flux-prediction+coef[0, :, None]
    r2 = 1-residual.var(axis=1)/flux.var(axis=1)
    return prediction, residual, r2


def score(v, rule, flux):
    data = v.values.copy()
    data[:2] = flux
    return apply(Exposure(v.cad, v.t, data, v.crowd), rule)[0]["margin"]


def independent(t, sector):
    # Approximate linear magnitude-to-flux conversion. Ranks ignore scale.
    angle = (2*np.pi*FREQ)*t[:, None]
    rng = np.random.default_rng([2379, TIC, sector])
    phase = rng.uniform(0, 2*np.pi, (len(FREQ), 99))
    return 1-np.log(10)/2500*((np.cos(angle)*AMP) @ np.cos(phase) -
                              (np.sin(angle)*AMP) @ np.sin(phase))


def run():
    lock(HERE/"confirm_lock.json")
    f = bank("nearby")[str(TIC)]["memory"]
    assert (f["mode"], f["k"], f["d"]) == (3, 4, 2)
    fits, draws, trace = [], [], []
    for stage in "ABC":
        r = next(r for r in panel("nearby", stage) if r["TICID"] == TIC)
        v = read_visit(r)
        t, y = (v.t-.5)/720, v.values[:2]
        measured = score(v, f, y)
        for offset in OFFSETS:
            star, residual, r2 = project(t, y, FREQ+offset)
            fits.append(dict(stage=stage, sector=r["sector"], offset=offset, n=len(t),
                             measured=measured, r2_pdc=r2[0], r2_sap=r2[1],
                             fit=score(v, f, star), residual=score(v, f, residual)))
            if offset == 0 and stage == "C":
                mean = y[0].mean()
                for time, data, fit in zip(24*t, y[0], star[0], strict=True):
                    if time > 4:
                        break
                    trace.append(dict(hour=time, observed=1000*(data/mean-1), fit=1000*(fit/mean-1)))
        trials = [score(v, f, wave) for wave in independent(t, r["sector"]).T]
        for j, margin in enumerate(trials):
            draws.append(dict(stage=stage, sector=r["sector"], draw=j, margin=margin,
                              passed=margin >= MIN))
        print(stage, fits[-len(OFFSETS)], "syntheses above cut", sum(a >= MIN for a in trials),
              "median", np.median(trials))
    csv("beta.csv", fits)
    csv("beta_synthetic.csv", draws)
    csv("beta_trace.csv", trace)


if __name__ == "__main__":
    run()
