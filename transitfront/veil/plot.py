"""Show the most favorable gray-screen bounds alongside the approximate data."""
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from archive import ROOT
from envelope import bounds, loss, depth
from forecast import baseline, photometry, red_anchor


def plot():
    fig, (a, b) = plt.subplots(1, 2, figsize=(10.2, 4.4), constrained_layout=True)
    colors = ['#7a487c', '#9c4c14']
    trace = pd.read_csv(ROOT/'epoch.csv').dropna()
    x = np.linspace(.1, .245, 180)
    for k, (channel, law) in enumerate([('Spit36', ('quad', 'four')), ('Spit45', ('quad',))]):
        band = f'W{k+1}'
        lo, _, _ = bounds('KIC', 'Kepler', channel, loss(x), law)
        points = trace[trace.band == band]
        a.plot(x, depth(lo), c=colors[k], linestyle=('-', '--')[k], lw=2., label=f'{band} minimum')
        a.scatter(points.optical, points.infrared, marker=('o', 's')[k], s=48, facecolor=colors[k],
                  edgecolor='white', linewidth=.6, label=f'{band} from figure', zorder=5)
    a.set_title('KIC 8633785   ·   three visits')
    a.set_ylabel('Infrared fading (mag)')
    a.set_xlabel('Median G fading (mag)')
    a.set_xlim(x.min(), x.max())
    a.set_ylim(.035, .23)
    a.legend(loc='upper left', ncol=1, fontsize=9, frameon=False)
    data = photometry()
    close = pd.read_csv(ROOT/'quick.csv')
    r = close.r-baseline(data, 'r')
    g = close.g-baseline(data, 'g')
    err = np.hypot(close.err_r, close.err_g)
    b.errorbar(r, g-r, xerr=close.err_r, yerr=err, fmt='o', ms=4, c='#184775',
               lw=.9, label='ZTF within two hours')
    x = np.linspace(.13, 2.45, 181)
    normalized = loss(x)/loss(red_anchor(data)-baseline(data, 'r'))
    _, hi, _ = bounds('J1812', 'Sloanr', 'Sloang', normalized)
    b.plot(x, depth(hi)-x, c='#006568', lw=2.3, label='Maximum gray reddening')
    b.set_title('J1812   ·   28 close pairs')
    b.set_xlabel('r fading (mag)')
    b.set_ylabel('Change in g − r (mag)')
    b.set_xlim(.08, 2.49)
    b.set_ylim(-.12, .98)
    b.legend(loc='upper left', frameon=False, fontsize=9)
    for ax in (a, b):
        ax.grid(axis='y', alpha=.2)
        ax.spines[['right', 'top']].set_visible(False)
    fig.savefig(ROOT/'colors.png', dpi=145)
    plt.close(fig)


if __name__ == '__main__':
    plot()
