"""Fit more realistic direct eclipse shapes on early I and freeze them before V."""
from pathlib import Path
import sys

import numpy as np
import pandas as pd
from scipy.optimize import least_squares, nnls
from model import ROOT, FMT, distance, load, project

sys.path.append(str(Path(__file__).resolve().parents[1]/'twice'))
from binary import blocked

PARAM = 'ratio impact1 impact2 h1 h2 offset1 offset2 limb1 limb2'.split()


def disk(phase, radius, impact, half, limb, order):
    """Distance at first/last contact = 1+radius. Use a straight track locally."""
    use = phase < half
    d = (1+radius)*np.sqrt(impact**2+(1-impact**2)*(phase[use]/half)**2)
    d = np.r_[d, (1+radius)*impact]
    one, zero = np.ones_like(d), np.zeros_like(d)
    cut = blocked((one, zero, one), (one*radius, zero, one*radius), d, zero, limb, order)
    curve = np.zeros_like(phase)
    curve[use] = cut[:-1]/np.pi
    return curve, cut[-1]/np.pi


def profiles(phases, secondary, params, order=48):
    k, b1, b2, h1, h2, o1, o2, u1, u2 = params
    a, f = disk(distance(phases-o1), k, b1, h1, u1, order)
    b, g = disk(distance(phases-secondary-o2), 1/k, b2, h2, u2, order)
    return np.column_stack([a, b]), np.array([f, g])


def physical(x, y):
    light = nnls(x, y)[0]
    if light.sum() > 1:
        col = x[:, 0]-x[:, 1]
        a = np.clip(col @ (y-x[:, 1])/(col @ col), 0., 1.)
        light = np.array([a, 1-a])
    return light


def fit(data, r):
    def residual(p, report=False):
        a, frac = profiles(data.p, r.phase, p, 192 if report else 48)
        x = project(data.w[:, None]*a, data.q)
        light = physical(x, data.y)
        e = data.y-x @ light
        if report:
            check, _ = profiles(data.p, r.phase, p)
            return dict(rms=np.sqrt(np.mean(e**2)), light1=light[0], light2=light[1],
                        depth1=frac[0]*light[0], depth2=frac[1]*light[1],
                        delta=np.max(abs((a-check) @ light)))
        return e

    bounds = ([.15, 0., 0., .9*r.w1, .9*r.w2, -.02, -.02, 0., 0.],
              [4., .96, .96, 4*r.w1, 4*r.w2, .02, .02, .95, .95])
    trials = []
    for k in [.5, .82, 1., 1.35, 2.]:
        for b in [.15, .55]:
            start = [k, b, b, 2*r.w1, 2*r.w2, 0., 0., .45, .45]
            result = least_squares(residual, start, bounds=bounds, max_nfev=160, diff_step=1e-5,
                                    ftol=2e-8, xtol=2e-8)
            trials.append(result)
    best = min(trials, key=lambda a: a.cost)
    params = np.round(best.x, 9)
    return dict(id=r.id, **dict(zip(PARAM, params)), **residual(params, True))


def leaders():
    late = pd.read_csv(ROOT/'later.csv')
    chosen = set(late.loc[late.i_pass, 'id'])
    pred = pd.read_csv(ROOT/'predictions.csv')
    return {r.id: r for r in pred.itertuples() if r.id in chosen}


if __name__ == '__main__':
    targets = leaders()
    rows = []
    for key, data in load('early', targets):
        record = fit(data, targets[key])
        rows.append(record)
        print(record, flush=True)
    pd.DataFrame(rows).to_csv(ROOT/'disks.csv', index=False, float_format=FMT)
