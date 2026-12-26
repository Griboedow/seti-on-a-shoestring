"""Conditional sensitivity in independently sampled sign-flip ensembles."""
import numpy as np
import pandas as pd
from archive import ROOT
from train import FMT, model
from scan import BANDS, CAPS, Scan, signs, ranks
from physics import check, signal

SIM = 4096


def simulate(a, b):
    check([a, b], CAPS)
    ref = a.ordinary[[0, -1]]
    null = [a.null(), b.null()]
    realization = [s.resid[:, None]*signs(len(s.nights), SIM, 12412+i)[s.groups]
                   for i, s in enumerate([a, b])]
    out = []
    for q in np.r_[1., CAPS]:
        for physical in ([False, True] if q < 1. else [False]):
            gains, deltas = [], []
            for i, sample in enumerate([a, b]):
                ideal = np.minimum(sample.x, q)
                measured = signal(sample, q, *ref) if physical else ideal
                deltas.append(np.max(abs(measured-ideal)))
                mu = sample.mean+sample.ordinary[-1]*(measured-sample.x)
                gains.append(sample.gains(mu[:, None]+realization[i]))
            first = np.where(a.support[:, None], gains[0], -np.inf)
            choice = np.argmax(first, axis=0)
            score = first.max(axis=0)
            pa = ranks(null[0][a.support].max(axis=0), score)
            valid = (pa <= .01) & (score > 0)
            all_p = np.stack([ranks(n, s) for n, s in zip(null[1], gains[1])])
            selected = choice, np.arange(SIM)
            confirmed = valid & b.support[choice] & (all_p[selected] <= .05) & (gains[1][selected] > 0)
            exact = CAPS[choice] == q
            out.append(dict(q=q, limb=physical, draws=SIM, first=valid.sum(), both=confirmed.sum(),
                            correct=np.sum(exact & confirmed), max_diameter=deltas[0], max_k=deltas[1]))
    return pd.DataFrame(out)


if __name__ == '__main__':
    samples = [Scan(b, model()) for b in BANDS]
    results = simulate(*samples)
    print(results.to_string(index=False))
    results.to_csv(ROOT/'recovery.csv', index=False, float_format=FMT)
