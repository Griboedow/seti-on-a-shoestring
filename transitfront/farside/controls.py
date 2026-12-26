"""Descriptive diagnostics of the two systems selected by the I tests."""

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.optimize import nnls
from model import ROOT, FMT, load, orthogonal, project
from photospheres import PARAM, leaders, profiles
from validate import coupled, design


def shapes(data, r, pars, kind):
    lag = -r.lag if kind == 'negative_lag' else r.lag
    x, n = design(data, r, lag)
    y = data.y.copy()
    df = data.df
    if 'disk' in kind:
        direct, center = profiles(data.p, r.phase, pars, order=192)
        x[:, :2] = project(data.w[:, None]*direct/center, data.q)
    if 'four' in kind:
        a = data.p[:, None]*np.array([6*np.pi, 8*np.pi])
        extra = np.column_stack([np.sin(a), np.cos(a)])*data.w[:, None]
        sub = orthogonal(project(extra, data.q))
        x, y = project(x, sub), project(y, sub)
        df -= sub.shape[1]
    direct = nnls(x[:, :2], y)[0]
    residual = y-x[:, :2] @ direct
    depth = np.linalg.solve(x.T @ x, x.T @ y)
    e = y-x @ depth
    noise = max(1., (e @ e)/(df-4))
    se = np.sqrt(np.diag(np.linalg.inv(x.T @ x))*noise)
    errors = [nnls(model, y)[1]**2 for model in (coupled(x, r, True), coupled(x, r, False))]
    scale = max(1., errors[0]/(df-2))
    out = dict(model=kind, primary=depth[0], secondary=depth[1], e1=depth[2], e2=depth[3],
               se1=se[2], se2=se[3], direct_rms=np.sqrt(np.mean((residual/data.w)**2)),
               vs_zero=(residual @ residual-errors[0])/scale, vs_same=(errors[1]-errors[0])/scale)
    return out, residual/data.w


def local(data, r):
    for j, (center, width) in enumerate([(r.lag, r.w1), ((r.lag+r.phase) % 1, r.w2)]):
        x = ((data.p-center+.5) % 1-.5)/width
        record = dict(feature=j+1, center=center)
        for label, lo, hi in [('left', -2.7, -1.5), ('inside', -1., 1.), ('right', 1.5, 2.7)]:
            use = (x >= lo) & (x <= hi)
            days = np.floor(data.t[use])
            nights = [np.median(data.f[use][days == day]) for day in np.unique(days)]
            record[label] = np.median(nights) if nights else np.nan
            record[f'n_{label}'] = len(nights)
        record['mean_minus_center'] = (record['left']+record['right'])/2-record['inside']
        record['min_minus_center'] = min(record['left'], record['right'])-record['inside']
        yield record


def show(axes, data, name, r, residuals):
    labels = ['Gaussian', 'Stellar disks']
    colors = ['#9e4414', '#136888']
    for j, (phase, width) in enumerate([(r.lag, r.w1), ((r.lag+r.phase) % 1, r.w2)]):
        ax = axes[j]
        coord = ((data.p-phase+.5) % 1-.5)/width
        use = abs(coord) <= 3.
        for i, resid in enumerate(residuals):
            x = coord[use]
            y = resid[use]*100
            ax.scatter(x, y, s=12, alpha=.68, color=colors[i], marker=['o', 'D'][i],
                       linewidth=0., label=labels[i])
        grid = np.linspace(-3., 3., 150)
        sign = [r.e1, r.e2][j]
        ax.plot(grid, sign*100*np.exp(-.5*grid**2), color='#252525', linestyle='--',
                linewidth=1.5, label='Early prediction')
        ax.axhline(0, color='#949494', lw=.75)
        ax.set_title(f'{name[-5:]}   ·   phase {phase:.3f}', weight='bold', loc='left', fontsize=11)
        ax.set_xlim(-3., 3.)
        ax.spines[['right', 'top']].set_visible(False)
        ax.tick_params(labelsize=9)


def main():
    chosen = leaders()
    rows, windows = [], []
    fig, axes = plt.subplots(2, 2, figsize=(8.8, 5.65), sharex=True, sharey='row')
    pars = pd.read_csv(ROOT/'disks.csv').set_index('id')
    for tag in ('early', 'late', 'V'):
        for name, data in load(tag, chosen):
            r = chosen[name]
            obs = []
            for kind in ['gaussian', 'disk', 'gaussian_four', 'disk_four', 'negative_lag']:
                result, residual = shapes(data, r, pars.loc[name, PARAM].to_numpy(float), kind)
                rows.append(dict(id=name, epoch=tag, **result))
                obs.append(residual)
            for record in local(data, r):
                windows.append(dict(id=name, epoch=tag, **record))
            if tag == 'late':
                show(axes[sorted(chosen).index(name)], data, name, r, obs[:2])
    for name, records in [('models', rows), ('local', windows)]:
        df = pd.DataFrame(records)
        print(df.round(5).to_string(index=False))
        df.to_csv(ROOT/f'{name}.csv', index=False, float_format=FMT)
    for ax in axes[:, 0]:
        ax.set_ylabel('Apparent loss (%)')
    for ax in axes[-1, :]:
        ax.set_xlabel('Offset in template widths')
    handles, labels = axes[0, 0].get_legend_handles_labels()
    fig.legend(handles, labels, loc='upper center', ncol=3, frameon=False, fontsize=10)
    fig.tight_layout(rect=(0, 0, 1, .94))
    fig.savefig(ROOT/'residuals.png', dpi=140)
    plt.close(fig)


if __name__ == '__main__':
    main()
