"""Descriptive phase coverage and paired error comparisons after validation."""
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from binary import ROOT, SECOND, HIGH_ORDER, predict
from compare import series
from search import nightly


def phases(groups):
    rows = []
    for label in ('early', 'late', 'V'):
        x = groups[label]
        x = x[x[:, 3] <= .15]
        e = .018 if label == 'V' else .012
        windows = [(0., e), (SECOND, e)] + [(start+span*k, span*.05)
                for start, span in [(0., SECOND), (SECOND, 1.-SECOND)] for k in (1/3, 2/3)]
        for j, (center, width) in enumerate(windows):
            use = abs((x[:, 1]-center+.5) % 1-.5) <= width
            night = nightly(x[use])
            rows.append(dict(epoch=label, window=j+1, center=center, half=width,
                             visits=use.sum(), nights=len(night),
                             median=np.median(night[:, 1]) if len(night) else np.nan))
    return pd.DataFrame(rows)


def compare(late):
    models = pd.read_csv(ROOT/'models.csv')
    residual = {}
    for _, row in models.iterrows():
        pars = row['cosi shift limb light1 light2 r1 r2 ratio'.split()].dropna().to_numpy(float)
        residual[row.model] = abs(late[:, 2]-predict(late[:, 1], pars, HIGH_ORDER))
    blocks, index, n = np.unique(late[:, 0]//30, return_counts=True, return_inverse=True)
    rng = np.random.default_rng(8705)
    counts = rng.multinomial(len(blocks), np.full(len(blocks), 1./len(blocks)), size=10000)
    rows = []
    for model in ['tide', 'equal']:
        diff = residual['sphere']-residual[model]
        boot = (counts @ np.bincount(index, weights=diff))/(counts @ n)
        a, b = np.quantile(boot, [.025, .975])
        rows.append(dict(model=model, months=len(blocks), visits=len(late),
                         mae_improvement=np.mean(diff), low=a, high=b))
    return pd.DataFrame(rows)


def figure(late):
    curves = pd.read_csv(ROOT/'forecasts.csv')
    sim = pd.read_csv(ROOT/'comparison.csv').query("epoch=='early'").set_index('model')
    fig, (a, b) = plt.subplots(1, 2, figsize=(10.5, 3.75), width_ratios=[1.6, 1])
    colors = dict(sphere='#b04a20', equal='#3474ad', tide='#008069')
    names = dict(sphere='Spheres', equal='Equal masses', tide='Free mass ratio')
    phase = (late[:, 1]+.2) % 1-.2
    a.scatter(phase, late[:, 2], s=10, marker='o', edgecolor='none', c='#505660', alpha=.64,
              label='Later I')
    b.axvline(0, color='#8c8c8c', lw=.8)
    b.axvline(100*sim.observed.iloc[0], color='#333333', lw=1.5, ls='--', label='Measured')
    for j, key in enumerate(colors):
        p = (curves.phase.to_numpy()+.2) % 1-.2
        k = p.argsort()
        a.plot(p[k], curves[key].to_numpy()[k], color=colors[key], lw=1.65,
               ls=[':', '--', '-'][j], label=names[key])
        row = sim.loc[key]
        b.plot(np.array([row.low, row.high])*100, [j, j], color=colors[key], lw=3,
               solid_capstyle='round')
        b.plot(100*row.mid, j, 'o', color=colors[key])
    a.set(xlim=(-.2, .8), xlabel='Orbital phase', ylabel='Flux / catalog maximum')
    a.set_title('A   Later observations and fixed predictions', loc='left', fontsize=11, weight='bold')
    b.set_title('B   Early sampling with noise', loc='left', fontsize=11, weight='bold')
    b.set(ylim=(-.55, 2.85), yticks=range(3), yticklabels=list(names.values()),
          xlabel='Apparent deficit f(0)  (%)')
    for ax in [a, b]:
        ax.spines[['right', 'top']].set_visible(False)
        ax.tick_params(labelsize=9)
    a.legend(frameon=False, loc='lower right', fontsize=8)
    b.legend(frameon=False, loc='upper left', fontsize=9)
    fig.tight_layout(w_pad=2)
    fig.savefig(ROOT/'forecast.png', dpi=145)
    plt.close(fig)


if __name__ == '__main__':
    data = series()
    late = data['late']
    late = late[late[:, 3] <= .15]
    for name, result in [('windows', phases(data)), ('paired', compare(late))]:
        print(result.to_string(index=False))
        result.to_csv(ROOT/f'{name}.csv', index=False, float_format='%.10g')
    figure(late)
