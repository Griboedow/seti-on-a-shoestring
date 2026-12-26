"""Supplementary test on a different observing epoch and instrument."""
import numpy as np
import pandas as pd
from archive import ROOT, read
from scan import Scan, CAPS, signs, ranks
from train import FMT, model

LABELS = {'I1_Spitzer_IRAC': 3.6, 'I2_Spitzer_IRAC': 4.5,
          'J_CTIO_ANDICAM': 1.25, 'H_CTIO_ANDICAM': 1.65}
COUNT = 4096


def rows(label):
    measurements = [[r[0], r[-2], r[-1], 0.] for r in read()
                    if r[1].startswith('mag') and r[2] == label]
    d = np.asarray(measurements)
    d = d[(d[:, 2] > 0) & np.all(np.isfinite(d), axis=1)]
    d[:, 2] = np.maximum(d[:, 2], .5*np.median(d[:, 2]))
    return d.T


def main():
    q = .85
    ix = int(np.flatnonzero(CAPS == q)[0])
    out = []
    spectra = model()
    for channel, wave in LABELS.items():
        data = rows(channel)
        for offset in (0., -.02, .02):
            s = Scan('k', spectra, custom=data, wavelength=wave*1e-6, offset=offset)
            gain = s.gains(s.y)[ix]
            _, coef = s.fit(np.minimum(s.x, q))
            rss = np.sum((s.resid*s.w)**2)
            result = dict(channel=channel, offset=offset, count=len(s.y), nights=len(s.nights),
                          above=s.counts[ix], supported=s.support[ix], gain=gain, rss=rss,
                          ordinary_slope=s.ordinary[-1], cap_slope=coef[-1])
            if channel.startswith('I1') and offset == 0.:
                null = s.null(seed=726)[ix]
                result['rank'] = ranks(null, gain)
                error = s.resid[:, None]*signs(len(s.nights), COUNT, 727)[s.groups]
                for edge, key in [(1., 'false_pass'), (q, 'recovered')]:
                    mu = s.mean+s.ordinary[-1]*(np.minimum(s.x, edge)-s.x)
                    trials = s.gains(mu[:, None]+error)[ix]
                    result[key] = np.sum((trials > 0.) & (ranks(null, trials) <= .05))
            out.append(result)
    results = pd.DataFrame(out)
    print(results.round(5).to_string(index=False))
    results.to_csv(ROOT/'infrared.csv', index=False, float_format=FMT)


if __name__ == '__main__':
    main()
