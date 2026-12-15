"""Freeze conditional SPHEREx predictions from the existing 2010 W3 fit."""
from pathlib import Path
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent
OLD = ROOT.parent / 'companion'
GRID = [200, 300, 400, 500, 600, 800, 1000, 1200]


def shape(wave, temp):
    return wave ** -3. / np.expm1(14387.76877 / (wave * temp))


def thermal(wave, temp):
    t = pd.read_csv(OLD / 'thermal.csv')
    r = t[(t.star_K == 3400) & (t.extra_K == temp)].iloc[0]
    return r.extra_mJy_5 * shape(wave, temp) / shape(5., temp)


def run():
    rows = []
    for temp in GRID:
        for label, band in [('D5', (3.90, 4.35)), ('D6', (4.45, 4.98)), ('edge', (4.80, 4.98))]:
            wave = np.linspace(*band, 501)
            extra = thermal(wave, temp)
            # Planning estimate only. The measured stellar locus sets the test.
            star = 12.8 * shape(wave, 3400.) / shape(4.6, 3400.)
            fraction = extra / (star + extra)
            rows.append(dict(extra_K=temp, band=label, low=band[0], high=band[1],
                             mJy_5=thermal(5., temp), median_mJy=np.median(extra),
                             planning_ratio=np.median(extra / star),
                             old_position_mas=np.median(fraction) * 66.3 * 15.5,
                             neighbour_mas=np.median(fraction) * 4400.))
    out = pd.DataFrame(rows)
    out.to_csv(ROOT / 'forecast.csv', index=False, float_format='%.8g')
    print(out[out.band == 'D6'].round(4).to_string(index=False))


if __name__ == '__main__':
    run()
