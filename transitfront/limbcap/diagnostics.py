"""Sensitivity of the selected threshold to phase, smoothing and individual nights."""
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from archive import ROOT
from scan import BANDS, CAPS, Scan
from train import FMT, FOURIER, fit, model, observe, Spectra


def diagnostics(band, selected):
    spectra = model()
    values = []
    q = CAPS[selected]

    def test(name, sample):
        ordinary_rss = np.sum((sample.w*sample.resid)**2)
        quad, _ = sample.fit(np.column_stack([sample.x, sample.x**2]))
        quad_gain = ordinary_rss-np.sum((sample.w*(sample.y-quad))**2)
        gains = sample.gains(sample.y)
        values.append(dict(band=band, control=name, nights=len(sample.nights),
                           ordinary_rss=ordinary_rss, slope=sample.ordinary[-1],
                           quadratic_gain=quad_gain, cap_gain=gains[selected],
                           cap_nights=sample.counts[selected], supported=sample.support[selected],
                           q=q, best_q=CAPS[np.argmax(np.where(sample.support, gains, -np.inf))]))

    nominal = Scan(band, spectra)
    test('nominal', nominal)
    for rv in (4, 8):
        test(f'rv_order_{rv}', Scan(band, model(rv=rv)))
    test('Fourier_clock', Scan(band, model(clock=FOURIER)))
    for offset in (-.02, .02):
        test(f'phase_{offset:.2f}', Scan(band, spectra, offset=offset))
    if band == 'diam':
        test('no_baseline', Scan(band, spectra, baseline=False))
    else:
        for t in (2, 4):
            test(f'temp_order_{t}', Scan(band, model(temperature=t)))

    raw = observe(band)
    for night in nominal.nights:
        sample = Scan(band, spectra, custom=raw[:, np.floor(raw[0]) != night])
        test(f'drop_{band}_{night:.0f}', sample)
    for source, order in [('vrad', 6), ('teff', 3)]:
        if source == 'teff' and band == 'diam':
            continue
        data = observe(source)
        for night in np.unique(np.floor(data[0])):
            params = fit(data, order, skip=night)[0]
            changed = Spectra(params, spectra.teff) if source == 'vrad' else Spectra(spectra.vrad, params)
            test(f'drop_{source}_{night:.0f}', Scan(band, changed))
    return pd.DataFrame(values)


def plot(selected):
    q = CAPS[selected]
    fig, axes = plt.subplots(1, 2, figsize=(10.2, 4.3), constrained_layout=True)
    colors = ['#006568', '#b65117']
    for i, (band, ax) in enumerate(zip(BANDS, axes)):
        s = Scan(band, model())
        _, clipped = s.fit(np.minimum(s.x, q))
        y = s.y if band == 'k' else s.y-s.base[:, 1]*s.ordinary[1]
        ax.errorbar(s.x, y, yerr=observe(band)[2]*(.2*np.log(10)*y if band == 'k' else 1.),
                    fmt='o', ms=4, color='#26456d', elinewidth=.75, alpha=.72, label='Measurements')
        x = np.linspace(0, 1, 401)
        ax.plot(x, s.ordinary[0]+s.ordinary[-1]*x, c=colors[0], lw=2.3, label='Ordinary expansion')
        ax.plot(x, clipped[0]+clipped[-1]*np.minimum(x, q), '--', c=colors[1],
                lw=2.3, label=f'Edge at {q:.0%}')
        ax.set_title(['Interferometry at reference baseline', 'K flux corrected for temperature'][i],
                     fontsize=13)
        ax.set_xlabel('Displacement from radial velocities')
        ax.set_ylabel(['Angular diameter (mas)', 'Relative diameter'][i])
        ax.set_xlim(-.045, 1.045)
        ax.grid(axis='y', alpha=.2)
        ax.spines[['right', 'top']].set_visible(False)
        if i == 0:
            ax.legend(loc='upper left', frameon=False, fontsize=9)
    fig.savefig(ROOT/'edge.png', dpi=145)
    plt.close(fig)


if __name__ == '__main__':
    original = pd.read_csv(ROOT/'diam.csv')
    j = int(original.index[original.selected][0])
    table = pd.concat([diagnostics(b, j) for b in BANDS], ignore_index=True)
    dropped = table.control.str.startswith('drop_')
    print(table[~dropped].round(4).to_string(index=False))
    print(table[dropped].groupby(['band', table.control.str.rsplit('_', n=1).str[0]]).cap_gain.agg(['min', 'max']))
    table.to_csv(ROOT/'controls.csv', index=False, float_format=FMT)
    plot(j)
