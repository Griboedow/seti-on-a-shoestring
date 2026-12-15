"""Fixed sign decision after three physically separated readouts."""
import json

import numpy as np
from scipy.special import ndtr

from model import HERE, W, COMMANDS, DELTA, SIGMA, N, angle, residual, stiffness, wrap


def success(r, noise):
    """First row positive, second negative."""
    z = wrap(r*np.array([[1.], [-1.]]))
    if not noise:
        return float((z > 0).mean())
    scale = np.sqrt(14)*noise
    p = sum(ndtr(((2*k+1)*np.pi-z)/scale)-ndtr((2*k*np.pi-z)/scale) for k in range(-3, 4))
    return float(np.mean(p))


def scores(r):
    return [success(r, i*SIGMA) for i in [0, 1, 2]]


def paired(r):
    shift = wrap(r[1:3]-r[:1])*np.array([[1.], [-1.]])
    return dict(correct=scores(r[1:3]), mean_shift_deg=float(np.degrees(shift.mean())),
                shift_sd_deg=float(np.degrees(shift.std())),
                sign_shift=float((shift > 0).mean()),
                close=float((abs(shift-4*DELTA) <= DELTA).mean()),
                quantiles_deg=np.degrees(np.percentile(shift, [1, 10, 50, 90, 99])).tolist())


def summary(q):
    z0, z1 = q["z0"], q["z1"]
    r = residual(q)
    v = np.exp(1j*(angle(z1)+2*angle(z0))).mean()
    phi = np.random.default_rng(31421).uniform(-np.pi, np.pi, N)
    passive = np.stack((np.cos(phi), -np.sin(phi)), axis=1)
    passive_transfer, budget = [], []
    for k in (1, 2):
        m = stiffness(k)
        after = z1[:, :2] @ m.T
        d = COMMANDS[k]
        ratio = 1+d/(4*W)
        bound = np.arcsin(abs(np.sin(d))*max(abs(ratio-1), abs(1/ratio-1)))+abs(d)
        assert bound <= DELTA
        amp = np.linalg.norm(after, axis=1)/np.linalg.norm(z1[:, :2], axis=1)
        change = wrap(angle(after)-angle(z1))
        assert np.max(abs(change)) <= bound
        budget.append(dict(bound_deg=np.degrees(bound),
                           max_phase_deg=np.degrees(np.max(abs(change))),
                           min_phase_deg=np.degrees(np.min(abs(change))),
                           magnitude_move=np.max(abs(amp-1)),
                           worst_magnitude_move=np.max(abs(np.linalg.svd(m, compute_uv=False)-1))))
        # An early passive displacement changes -R by twice the displacement.
        passive_transfer.append(2*wrap(angle(passive @ m.T)-phi))
    ideal = np.array([[DELTA], [-DELTA]])
    refined = np.max(abs(wrap(q["refined"]-r[:, ::32])))
    return dict(budget=budget, samples=len(z0),
                concentration=abs(v), mean_relation_deg=np.degrees(np.angle(v)),
                free_R_rms_deg=np.degrees(np.sqrt(np.mean(r[0]**2))),
                free_R_abs_quantiles_deg=np.degrees(np.percentile(abs(r[0]), [50, 90, 99])).tolist(),
                directionless_free=float((r[0] > 0).mean()),
                refined_max_rad=refined, detuned=paired(r),
                rotation=paired(r[[0, 3, 4]]), physical_passive=scores(np.stack(passive_transfer)),
                ideal_passive=scores(2*ideal), ideal_negative=scores(4*ideal))


if __name__ == "__main__":
    with np.load(HERE/"states.npz", allow_pickle=False) as data:
        out = json.dumps(summary(data), indent=2, allow_nan=False)
    print(out)
    if not (HERE/"results.json").exists():
        (HERE/"results.json").write_bytes((out+"\n").encode())
