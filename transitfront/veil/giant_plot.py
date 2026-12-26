"""Show direct measurements and the precomputed lower infrared bounds."""
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from archive import ROOT


def plot():
    visits = pd.read_csv(ROOT/'visits.csv').query('not halo')
    forecast = pd.read_csv(ROOT/'depths.csv').query('not halo and origin == "corrected"')
    fig, grid = plt.subplots(2, 2, figsize=(10.5, 6.2), width_ratios=(1.65, 1.))
    fig.subplots_adjust(left=.085, bottom=.105, top=.855, right=.985, hspace=.36, wspace=.23)
    colors = ['#16476b', '#a04715']
    names = ['KIC 8633785', 'KIC 9962694']
    for i, key in enumerate(['direct', 'giant']):
        x, y = grid[i]
        g = pd.read_csv(ROOT/f'{key}_gaia.csv')
        x.scatter(2000+(g.mjd-51544.5)/365.25, g.g, marker='o', s=12, color='#35383b',
                  alpha=.78, label='Gaia G')
        for k, band in enumerate((1, 2)):
            d = visits[(visits.star == key) & (visits.band == band)]
            x.plot(2000+(d.mjd-51544.5)/365.25, d.corrected, c=colors[k], marker='os'[k],
                   ms=4, lw=1.1, label=f'NEOWISE W{band}')
            f = forecast[(forecast.star == key) & (forecast.band == band)]
            t = np.arange(len(f))+.115*(2*k-1)
            y.vlines(t, f.y.values, f.forecast.values, color=colors[k], alpha=.7, lw=1.2)
            y.scatter(t, f.forecast, marker='_', s=190, linewidths=2.8,
                      label='Minimum from G' if k == 0 else None, color=colors[k])
            y.scatter(t, f.y, marker='os'[k], s=34, color=colors[k], zorder=5)
        y.set_xticks(np.arange(len(f)), labels=[str(round(d)) for d in forecast.query('star == @key and band == 1').mjd])
        y.set_xlim(-.48, len(f)-.52)
        x.set_xlim(2014., 2024.65)
        x.set_title(names[i], loc='left', fontsize=13)
        y.set_title('Matched visits', loc='left', fontsize=12)
        x.set_ylabel('Fading (mag)')
        if i:
            x.set_xlabel('Year')
            y.set_xlabel('Visit center (approximate MJD)')
        for ax in (x, y):
            ax.grid(axis='y', alpha=.18)
            ax.axhline(0., color='#596b7d', lw=.8, zorder=-1)
            ax.spines[['top', 'right']].set_visible(False)
    handles, labels = grid[0, 0].get_legend_handles_labels()
    a, b = grid[0, 1].get_legend_handles_labels()
    fig.legend(handles+a, labels+b, ncol=4, frameon=False, loc='upper center',
               bbox_to_anchor=(.51, .986))
    fig.savefig(ROOT/'giants.png', dpi=145)
    plt.close(fig)


if __name__ == '__main__':
    plot()
