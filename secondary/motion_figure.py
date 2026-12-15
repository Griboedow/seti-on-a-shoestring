"""Plot the frozen leakage test and the wider comparison sample."""
from pathlib import Path
import matplotlib.pyplot as plt
import pandas as pd
import numpy as np

ROOT = Path(__file__).resolve().parent
BLUE, RUST, GREEN, INK = '#2164a0', '#b35425', '#087967', '#182d42'
plt.rcParams.update({'font.size': 10, 'axes.spines.top': False, 'axes.spines.right': False,
                     'axes.labelcolor': INK, 'text.color': INK, 'axes.titlecolor': INK})


def run():
    tile = pd.read_csv(ROOT / 'tile_epochs.csv')
    d = pd.read_csv(ROOT / 'motion_epochs.csv')
    fig, ax = plt.subplots(3, 2, sharex=True, sharey='row', figsize=(10.8, 8.6))
    for band in [1, 2]:
        p, q, r = ax[:,band-1]
        t = d[d.band == band]
        p.set_title(f'W{band}   ·   {3.4 if band == 1 else 4.6} μm', loc='left', fontweight='bold', fontsize=13)
        p.plot(t.year, 100*t.predicted, '-', lw=2., color=BLUE, label='Moving star, fixed templates')
        p.scatter(t.year, 100*t.nearby_corr, s=22, color=RUST, label='Fitted neighbour')
        for col, color, label, style in [('star', RUST,'Legacy star alone','o--'),
                 ('projected', BLUE, 'Including template overlap','-'), ('centered', GREEN, 'unTimely','D')]:
            q.plot(t.year, 100*(t[col]-1), style, color=color, label=label, ms=4.5,
                   lw=1.7 if style=='-' else 1.15, mfc='white' if style!='D' else color)
        g = tile[(tile.selection=='factor2') & (tile.field=='flux') & (tile.band==band)]
        r.fill_between(t.year, 100*(g.p05 - 1), 100*(g.p95 - 1), color=BLUE, alpha=.16,
                       label='114 controls, central 90%')
        r.plot(t.year, 100*(g.b - 1), 'o-', color=GREEN, label='HD 202410 B', ms=4.5, lw=1.2)
        for a in [p,q,r]:
            a.axhline(0, color='#8a989f', lw=.75, zorder=-1)
            a.grid(color='#e4e9ec', lw=.55, zorder=-2)
            a.set_axisbelow(True)
            a.set_xlim(2010, 2021.05)
            a.set_xticks(np.arange(2010,2021,2))
        p.set_ylim(-8.6,6.)
        q.set_ylim(-4.3,6.1)
        r.set_ylim(-3.3,3.3)
        r.set_xlabel('Year')
    for a, label in zip(ax[:,0], ['Neighbour change\n(% of stellar flux)',
                                   'Flux change (%)\n17 field controls', 'Flux change (%)\n114 tile controls']):
        a.set_ylabel(label)
    for row in ax:
        handles, labels = row[0].get_legend_handles_labels()
        row[1].legend(handles, labels, loc='center left', bbox_to_anchor=(1.03,.5),
                      frameon=False, handlelength=2., fontsize=9.7)
    fig.subplots_adjust(left=.097, right=.743, bottom=.105, top=.88, hspace=.18, wspace=.105)
    fig.text(.096,.95,'The fitted neighbour brightens as the star moves past it', weight='bold', fontsize=15)
    fig.text(.096,.914,'Different fits to the same WISE exposures reduce the apparent fading of HD 202410 B.',fontsize=11)
    fig.text(.096,.026,'All series are centred on their own median. The line across 2011–2013 spans an observing gap.', fontsize=9.5)
    fig.savefig(ROOT / 'motion.png', dpi=165, bbox_inches='tight', facecolor='white')
    plt.close(fig)


if __name__ == '__main__':
    run()
