"""Re-estimate both HARPS randomization distributions separately for each input."""
from itertools import product

import numpy as np
import pandas as pd

from archive import ROOT
from light import campaigns
from measure import datasets
from recovery import COUNT, accept, add_signal
from shadow import OFFSETS
from velocity import FMT, Selection, residuals

BATCH = 96


class Recalibrate:
    def __init__(self, selection):
        self.test = selection
        data = selection.data
        shifts = list(product(*(range(len(c.t)) for c in data)))
        shift_matrix = []
        for j in range(len(OFFSETS)):
            pieces = []
            for night, cut in enumerate(data):
                perm = np.array([np.roll(cut.design[:, j], -s) for s in range(len(cut.t))])
                pieces.append(perm[np.array(shifts)[:, night]])
            shift_matrix.append(np.column_stack(pieces)/selection.norm[j])
        self.moves = shift_matrix
        rng = np.random.default_rng(18811)
        self.signs = []
        self.fold = []
        for cut in data:
            blocks, ix = np.unique(np.floor(cut.t/15), return_inverse=True)
            signs = 2*rng.integers(2, size=(len(blocks), 65535), dtype=np.int8)-1
            self.signs.append(signs)
            self.fold.append(np.eye(len(blocks))[ix].T)
        self.signs = np.vstack(self.signs).astype(float).T

    def cyclic(self, data, threshold):
        residuals = np.vstack(data)
        result = np.empty(len(threshold))
        for start in range(0, len(threshold), BATCH):
            ix = slice(start, start+BATCH)
            x = residuals[:, ix]
            upper = threshold[ix]-1.e-10
            passed = self.moves[0] @ x >= upper
            for transform in self.moves[1:]:
                passed |= transform @ x >= upper
            result[ix] = passed.mean(axis=0)
        return result

    def blocks(self, data, threshold):
        compressed = []
        for j in range(len(OFFSETS)):
            series = [fold @ (c.design[:, j, None]*y)
                      for fold, c, y in zip(self.fold, self.test.data, data)]
            compressed.append(np.vstack(series)/self.test.norm[j])
        result = np.empty(len(threshold))
        for start in range(0, len(threshold), BATCH):
            ix = slice(start, start+BATCH)
            upper = threshold[ix]-1.e-10
            passed = self.signs @ compressed[0][:, ix] >= upper
            for folded in compressed[1:]:
                passed |= self.signs @ folded[:, ix] >= upper
            result[ix] = (1+passed.sum(axis=0))/65536.
        return result

    def check(self):
        ref = self.test
        data = [c.residual[:, None] for c in ref.data]
        maximum = np.array([ref.observed.max()])
        np.testing.assert_allclose(self.cyclic(data, maximum), ref.p_cycle[ref.winner], atol=1e-14)
        np.testing.assert_allclose(self.blocks(data, maximum), ref.p_wild[ref.winner], atol=1e-14)

    def evaluate(self, y):
        ref = self.test
        x = [cut.proj @ noise for cut, noise in zip(ref.data, y)]
        proj = np.stack([s.design.T @ series for s, series in zip(ref.data, x)])
        scores = proj.sum(axis=0)/ref.norm[:, None]
        choice = scores.argmax(axis=0)
        ii = choice, np.arange(len(choice))
        best = scores[ii]
        opacity = best/ref.norm[choice]
        votes = np.sum(proj[:, ii[0], ii[1]] > 0, axis=0)
        eligible = (opacity > 0) & (opacity <= 1.) & (votes >= 2)
        shifted = eligible.copy()
        shifted[eligible] = self.cyclic([z[:, eligible] for z in x], best[eligible]) <= .01
        accepted = shifted.copy()
        accepted[shifted] = self.blocks([z[:, shifted] for z in x], best[shifted]) <= .01
        return choice, opacity, eligible, shifted, accepted


def main():
    rv = Selection([s.exterior() for s in datasets(True)])
    repeat = Recalibrate(rv)
    repeat.check()
    samples = [[s.exterior() for s in series] for name, series in campaigns(datasets(False)).items()
               if name.startswith('TESS')]
    vel_noise = residuals(rv.data, count=COUNT, seed=48812)
    rng = np.random.default_rng(48813)
    phot_noise = [[s.residual[:, None]*(2*rng.integers(2, size=COUNT, dtype=np.int8)-1)
                   for s in data] for data in samples]
    cases = [(1, 'pair', 0.)]
    cases += [(i, 'pair', tau) for i in range(len(OFFSETS)) for tau in (.1, .25, .5, 1.)]
    cases += [(1, mode, tau) for mode in ('leading', 'trailing') for tau in (.1, .25, .5, 1.)]
    out = []
    for i, mode, tau in cases:
        y = add_signal(vel_noise, rv.data, i, mode, tau)
        chosen, estimate, eligible, shifted, rv_ok = repeat.evaluate(y)
        confirmations, matches = [], []
        for data, error in zip(samples, phot_noise):
            trial = add_signal(error, data, i, mode, tau)
            confirmation, _, matched = accept(data, trial, chosen, estimate)
            confirmations.append(confirmation)
            matches.append(matched)
        confirmed = np.logical_and.reduce(confirmations)
        matched = np.logical_and.reduce(matches)
        joint = confirmed & rv_ok
        exact = chosen == i if tau else np.zeros(COUNT, bool)
        row = dict(shape=mode, d=OFFSETS[i] if tau else np.nan, opacity=tau, trials=COUNT,
                   eligible=eligible.sum(), shifted=shifted.sum(), harps=rv_ok.sum(),
                   campaigns=confirmed.sum(), joint=joint.sum(), joint_correct=(joint & exact).sum(),
                   balanced=(joint & matched).sum())
        out.append(row)
        print(mode, OFFSETS[i], tau, 'HARPS', row['harps'], 'joint', row['joint'],
              'balanced', row['balanced'], flush=True)
    pd.DataFrame(out).to_csv(ROOT/'nested.csv', index=False, float_format=FMT)


if __name__ == '__main__':
    main()
