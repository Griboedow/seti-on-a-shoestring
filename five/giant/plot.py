"""Show the photosphere color required by the stressed eclipse model."""
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from annulus import table, ROOT

DARK, TEAL, WARM = '#173344', '#08776d', '#a94620'


def draw():
    peers, outer = table('peers'), table('outer')
    stats, later = table('budget'), table('outer_budget')
    groups = [peers.iloc[1:], peers.iloc[1:51]]
    groups.extend(outer[outer.cc_flags.str[:2] == flags] for flags in ('00', 'hh'))
    labels = ['Inner\n100', 'Nearest\n50', f'Outer 00\n{len(groups[2])}', f'Outer hh\n{len(groups[3])}']
    fig, axes = plt.subplots(1, 2, figsize=(10,4.7), sharey=True)
    fig.subplots_adjust(left=.085, right=.985, bottom=.16, top=.78, wspace=.08)
    fig.text(.085,.927,'How blue would the eclipsed giant need to be?',
             color=DARK, size=17, weight='bold')
    fig.text(.085,.869,'KIC 8633785   /   Optical peers vs. the most permissive color bound from the three visits',
             color=DARK, size=11)
    rng = np.random.default_rng(20261227)
    for band, ax in enumerate(axes, 1):
        a = stats[(stats.catalog=='AllWISE') & (stats.band==band)]
        b = later[(later.catalog=='AllWISE') & (later.band==band)]
        match = [a.iloc[0], a.iloc[1]]
        for flag in ('00','hh'):
            keep = b[b['flags']==flag]
            match.append(keep.iloc[0] if len(keep) else None)
        y = a.max_star_color.iloc[0]
        ax.axhspan(1.0, y, color='#f9e6d9')
        ax.axhline(y, color=WARM, lw=1.5)
        ax.text(.96, y-.077, f'Star alone ≤ {y:.3f} mag', ha='right', va='top',
                transform=ax.get_yaxis_transform(), color=WARM, weight='bold', size=10)
        ax.axhline(a.color.iloc[0], color=DARK, lw=1.2, ls=(0,(4,4)))
        for j,(g,r) in enumerate(zip(groups,match)):
            yy = g.phot_g_mean_mag-g[f'w{band}mpro']
            ax.scatter(j+rng.uniform(-.24,.24,len(g)), yy, s=12, c=TEAL, lw=0, alpha=.48)
            if r is not None:
                ax.plot([j-.28,j+.28], [r.peer]*2, color=DARK, lw=2.7)
                ax.plot([j,j],[r.peer-r.cut,r.peer], color=DARK, lw=1.25)
                ax.plot([j-.1,j+.1], [r.peer-r.cut]*2, color=DARK, lw=1.25)
        ax.set_xlim(-.58,3.58)
        ax.set_xticks(range(4),labels)
        ax.tick_params(colors=DARK, length=0, pad=5)
        ax.set_title(f'G − W{band}  (mag)    /    target {a.color.iloc[0]:.3f}', loc='left',
                     color=DARK, size=11, weight='bold')
        ax.grid(axis='y', color='#d7e3e5', lw=.6)
        ax.set_axisbelow(True)
        for side in ax.spines.values():
            side.set_visible(False)
    axes[0].set_ylim(1.72, max(3.12, max(ax.dataLim.ymax for ax in axes)+.07))
    fig.savefig(ROOT/'colors.png', dpi=160)
    plt.close(fig)


if __name__ == '__main__':
    draw()
