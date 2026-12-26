"""Conditional joint recovery using preserved nights and whole TESS events."""
import numpy as np
import pandas as pd
from scipy.stats import binom

from archive import ROOT
from light import campaigns
from measure import datasets
from shadow import OFFSETS
from velocity import FMT, Selection, residuals, upper_rank

COUNT = 4096


def response(data, true_index, model):
    if model == 'pair':
        return [s.design[:, true_index] for s in data]
    side = {'leading': 0, 'trailing': 1}[model]
    return [s.split[:, true_index, side] for s in data]


def add_signal(errors, data, index, mode, opacity):
    return [noise+opacity*signal[:, None]
            for noise, signal in zip(errors, response(data, index, mode))]


def select(rv, y):
    index = np.arange(COUNT)
    numerators = np.stack([s.design.T @ noise for s, noise in zip(rv.data, y)])
    scores = numerators.sum(axis=0)/rv.norm[:, None]
    choice = scores.argmax(axis=0)
    maximum = scores[choice, index]
    opacity = maximum/rv.norm[choice]
    p_cycle = upper_rank(rv.cycle, maximum)
    p_wild = upper_rank(rv.wild, maximum)
    votes = np.sum(numerators[:, choice, index] > 0, axis=0)
    passed = ((opacity > 0) & (opacity <= 1.) & (votes >= 2) &
              (p_cycle <= .01) & (p_wild <= .01))
    return choice, opacity, passed


def accept(data, y, choice, opacity):
    observed = np.vstack(y)
    decisions = np.zeros(COUNT, dtype=bool)
    signs_pass = decisions.copy()
    matched = decisions.copy()
    for j in range(len(OFFSETS)):
        ind = choice == j
        if not ind.any():
            continue
        shape = np.vstack([s.split[:, j, :] for s in data])
        slopes = np.linalg.pinv(shape) @ observed[:, ind]
        individual = np.stack([(s.design[:, j] @ noise[:, ind])/s.denom[j]
                               for s, noise in zip(data, y)])
        pos = np.sum(individual > 0, axis=0)
        sign_ok = binom.sf(pos-1, len(data), .5) <= .01
        median = np.median(individual, axis=0)
        same_size = (opacity[ind]*.5 <= median) & (median <= opacity[ind]*2.)
        signs_pass[ind] = sign_ok & (slopes.min(axis=0) > 0)
        decisions[ind] = signs_pass[ind] & same_size
        matched[ind] = decisions[ind] & (slopes.min(axis=0) >= .5*slopes.max(axis=0))
    return decisions, signs_pass, matched


def main():
    rv = Selection([s.exterior() for s in datasets(True)])
    samples = [[s.exterior() for s in series] for name, series in campaigns(datasets(False)).items()
               if name.startswith('TESS')]
    vel_noise = residuals(rv.data, count=COUNT, seed=18812)
    rng = np.random.default_rng(18813)
    phot_noise = [[s.residual[:, None]*(2*rng.integers(2, size=COUNT, dtype=np.int8)-1)
                   for s in data] for data in samples]
    cases = [(1, 'pair', 0.)]
    cases += [(i, 'pair', tau) for i in range(len(OFFSETS)) for tau in (.1, .25, .5, 1.)]
    cases += [(1, mode, tau) for mode in ('leading', 'trailing') for tau in (.1, .25, .5, 1.)]
    out = []
    for i, mode, tau in cases:
        y = add_signal(vel_noise, rv.data, i, mode, tau)
        chosen, estimate, rv_ok = select(rv, y)
        passed, signs = [], []
        for data, error in zip(samples, phot_noise):
            trial = add_signal(error, data, i, mode, tau)
            confirmation, dips, _ = accept(data, trial, chosen, estimate)
            passed.append(confirmation)
            signs.append(dips)
        confirmed = np.logical_and.reduce(passed)
        both_dips = np.logical_and.reduce(signs)
        joint = confirmed & rv_ok
        exact = chosen == i if tau else np.zeros(COUNT, bool)
        out.append(dict(shape=mode, d=OFFSETS[i] if tau else np.nan, opacity=tau, trials=COUNT,
                        chosen_correct=exact.sum(), harps=rv_ok.sum(), signs_and_sides=both_dips.sum(),
                        both_campaigns=confirmed.sum(), joint=joint.sum(), joint_correct=(joint & exact).sum()))
    result = pd.DataFrame(out)
    print(result.to_string(index=False))
    result.to_csv(ROOT/'recovery.csv', index=False, float_format=FMT)


if __name__ == '__main__':
    main()
