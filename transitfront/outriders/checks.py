"""Model sensitivity and a compact view of the exterior measurements."""
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from archive import ROOT
from light import campaigns, evaluate, forecast
from measure import datasets
from shadow import OFFSETS
from velocity import FMT, Selection


def diagnostics():
    j, expected = forecast()
    out = []
    velocities = datasets(True)
    flux = campaigns(datasets(False))
    cases = [('nominal', {}), ('mask_3min', dict(extra=3.)),
             ('mask_6min', dict(extra=6.)), ('earlier_2min', dict(lag=-2.)),
             ('later_2min', dict(lag=2.)), ('weaker_limb', dict(limb=(.25, .12))),
             ('stronger_limb', dict(limb=(.70, .15))), ('no_slope', dict(trend=False))]
    for label, kwargs in cases:
        cut = [s.exterior(**kwargs) for s in velocities]
        fit = Selection(cut)
        row = dict(control=label, best=OFFSETS[fit.winner], harps_best=fit.slope[fit.winner],
                   fixed=OFFSETS[j], harps_fixed=fit.slope[j],
                   cycle_best=fit.p_cycle[fit.winner], signs_best=fit.p_wild[fit.winner])
        for group, records in flux.items():
            data = [s.exterior(**kwargs) for s in records]
            report = evaluate(group, data, j, expected)
            row[group] = report['median']
            if group.startswith('TESS'):
                row[f'{group}_upper'] = report['upper']
        out.append(row)
    result = pd.DataFrame(out)
    print(result.round(5).to_string(index=False))
    result.to_csv(ROOT/'checks.csv', index=False, float_format=FMT)


def folded(cuts, j, expected, axis):
    intervals = np.arange(57., 98., 4.)
    times = np.concatenate([s.t for s in cuts])
    residual = np.concatenate([s.residual/s.w for s in cuts])*1.e6
    target = np.concatenate([expected*s.design[:, j]/s.w for s in cuts])*1.e6
    bins = np.digitize(abs(times), intervals)
    for i, side in enumerate((-1, 1)):
        positions, median, se, forecast = [], [], [], []
        for b in range(1, len(intervals)):
            good = (bins == b) & (times*side > 0)
            groups = np.repeat(np.arange(len(cuts)), [len(s.t) for s in cuts])
            per_event = [np.mean(residual[good & (groups == g)]) for g in np.unique(groups[good])]
            positions.append(times[good].mean())
            median.append(np.mean(per_event))
            se.append(np.std(per_event, ddof=1)/np.sqrt(len(per_event)))
            forecast.append(target[good].mean())
        axis[i].errorbar(positions, median, se, fmt='o', ms=4, c='#184775', lw=1.1, capsize=2)
        axis[i].plot(positions, forecast, color='#b44627', lw=2.15)


def plot():
    j, expected = forecast()
    fig, grid = plt.subplots(3, 2, figsize=(9.4, 6.5), sharey='row', sharex='col')
    fig.subplots_adjust(left=.116, right=.985, bottom=.109, top=.885, hspace=.165, wspace=.06)
    rv = [s.exterior() for s in datasets(True)]
    for i, side in enumerate((-1, 1)):
        axis = grid[0, i]
        for k, s in enumerate(rv):
            show = (s.t*side > 0) & (abs(s.t) <= 100)
            axis.errorbar(s.t[show], s.residual[show]/s.w[show], 1/s.w[show], fmt='o',
                          label='Measurements' if not k else None, color='#184775', lw=1., ms=4.2)
            axis.scatter(s.t[show], expected*s.design[show, j]/s.w[show], marker='x', color='#b44627',
                         label='Pair forecast' if not k else None, s=34, linewidths=1.65, zorder=5)
        axis.set_title(['Before the planet crosses', 'After the planet leaves'][i], fontsize=13, pad=9)
    grid[0, 0].set_ylabel('HARPS\nVelocity (m/s)')
    by_band = campaigns(datasets(False))
    for k in (1, 2):
        cuts = [s.exterior() for s in by_band[f'TESS_{k}']]
        folded(cuts, j, expected, grid[k])
        grid[k, 0].set_ylabel(f'TESS campaign {k}\nFlux (ppm)')
    for row in grid:
        for i, axis in enumerate(row):
            axis.spines[['right', 'top']].set_visible(False)
            axis.axhline(0., color='#6b7990', lw=.95, alpha=.5, zorder=0)
            axis.set_xlim(*[(-101, -56), (56, 101)][i])
            axis.grid(axis='y', alpha=.2)
            axis.set_xticks(np.arange(60, 101, 10)*(-1 if i == 0 else 1))
    fig.legend(*grid[0, 0].get_legend_handles_labels(), loc='upper center',
               ncol=2, frameon=False, bbox_to_anchor=(.55, 1.005))
    fig.text(.55, .025, 'Minutes from transit center', ha='center', fontsize=11)
    fig.savefig(ROOT/'forecast.png', dpi=150)
    plt.close(fig)


if __name__ == '__main__':
    diagnostics()
    plot()
