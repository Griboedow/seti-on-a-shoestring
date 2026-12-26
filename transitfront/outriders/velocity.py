"""Choose one spacing from HARPS alone and freeze its inferred opacity."""
from itertools import product

import numpy as np
import pandas as pd
from archive import ROOT
from measure import datasets
from shadow import OFFSETS

FMT = '%.12g'


def upper_rank(null, observed):
    threshold = np.searchsorted(np.sort(null), np.asarray(observed)-1.e-10)
    return 1-threshold/len(null)


def residuals(data, count=65535, seed=18811, width=15.):
    rng = np.random.default_rng(seed)
    flips = []
    for cut in data:
        groups, idx = np.unique(np.floor(cut.t/width), return_inverse=True)
        s = 2*rng.integers(2, size=(len(groups), count), dtype=np.int8)-1
        flips.append(s[idx]*cut.residual[:, None])
    return flips


def shifted_projection(data):
    cycles = []
    for cut in data:
        permutations = np.column_stack([np.roll(cut.residual, i) for i in range(len(cut.t))])
        cycles.append(cut.design.T @ permutations)
    comb = np.array(list(product(*(range(c.shape[1]) for c in cycles))))
    return sum(c[:, ix] for c, ix in zip(cycles, comb.T))


class Selection:
    def __init__(self, data, width=15.):
        self.data = data
        self.norm = np.sqrt(sum(c.denom for c in data))
        self.per_night = np.stack([c.estimate for c in data])
        self.observed = sum(c.design.T @ c.residual for c in data)/self.norm
        self.slope = self.observed/self.norm
        self.winner = int(np.argmax(self.observed))
        cycle = shifted_projection(data)
        twice = residuals(data, width=width)
        wild = sum(c.design.T @ dr for c, dr in zip(data, twice))
        self.cycle = np.max(cycle/self.norm[:, None], axis=0)
        self.wild = np.r_[np.max(self.observed), np.max(wild/self.norm[:, None], axis=0)]
        self.p_cycle = upper_rank(self.cycle, self.observed)
        self.p_wild = upper_rank(self.wild, self.observed)

    def table(self):
        rows = []
        for j, d in enumerate(OFFSETS):
            selected = j == self.winner
            npos = np.sum(self.per_night[:, j] > 0)
            passes = bool(selected and 0 < self.slope[j] <= 1 and npos >= 2 and
                          max(self.p_cycle[j], self.p_wild[j]) <= .01)
            row = dict(offset=d, selected=selected, opacity=self.slope[j], score=self.observed[j],
                       p_cycle=self.p_cycle[j], p_wild=self.p_wild[j], positive=npos, passed=passes)
            for k, cut in enumerate(self.data):
                row[cut.raw.label] = self.per_night[k, j]
            rows.append(row)
        return pd.DataFrame(rows)


if __name__ == '__main__':
    series = datasets(True)
    cuts = [s.exterior() for s in series]
    model = Selection(cuts)
    table = model.table()
    print('Shift combinations', len(model.cycle))
    print(table.round(5).to_string(index=False))
    table.to_csv(ROOT/'velocity.csv', index=False, float_format=FMT)
    print(pd.DataFrame([s.planet() for s in series]).round(4))
