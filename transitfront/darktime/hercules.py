"""Descriptive cross-check after finding the displaced ASM control in Her X-1."""
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from search import ROOT, jackknife, read


def plot():
    name = 'Her X-1'
    row = next(r for r in pd.read_csv(ROOT/'targets.csv').itertuples() if r.name == name)
    clocks = {band: pd.read_csv(ROOT/f'{band}_clocks.csv').set_index('name').loc[name]
              for band in ['bat', 'asm']}
    bat, asm = clocks.values()
    offset = ((asm.t0-bat.t0)/bat.p+.5) % 1-.5
    assert bat.p == asm.p
    print('ASM clock offset in BAT cycles', offset)
    fig, axes = plt.subplots(2, 1, figsize=(7.8, 4.8), sharex=True)
    records = []
    for band, ax in zip(['asm', 'bat'], axes):
        path = pd.read_csv(ROOT/f'{band}_files.csv').set_index('name').at[name, 'local']
        t, dt, y, e = read(row, path, band == 'asm')
        cal = np.floor((t-50000)/row.period).astype(int) % 2 == 0
        med = np.median(y[cal])
        scatter = 1.4826*np.median(abs(y[cal]-med))
        w = 1/np.maximum(np.median(e[cal]), e)**2
        y = np.clip(y, med-6*scatter, med+6*scatter)
        t, dt, y, w = [arr[~cal] for arr in (t, dt, y, w)]
        cycles = (t-bat.t0)/bat.p
        phase = cycles-np.rint(cycles)
        group = np.rint(cycles).astype(int)//20
        edges = np.linspace(-.24, .24, 49)
        points = []
        for lo, hi in zip(edges, edges[1:]):
            m = (phase >= lo) & (phase < hi)
            _, ix = np.unique(group[m], return_inverse=True)
            a, b = [np.bincount(ix, weights=arr[m]) for arr in (w*y, w)]
            err = np.sqrt(len(a)-1)*np.std((a.sum()-a)/(b.sum()-b))
            points.append(dict(band=band, phase=.5*(lo+hi), n=m.sum(), rate=a.sum()/b.sum(), error=err))
        records.extend(points)
        df = pd.DataFrame(points)
        ax.axhline(0, color='#949494', lw=.65)
        if band == 'asm':
            loc = offset-.4*asm.half
            ax.axvspan(loc-.18*asm.half, loc+.18*asm.half, alpha=.3, color='#e5a436',
                       label='Displaced control')
            ax.axvspan(offset-.18*asm.half, offset+.18*asm.half, alpha=.22, color='#2368a2',
                       label='ASM center')
        ax.axvspan(-.18*bat.half, .18*bat.half, alpha=.22, color='#179362', label='BAT center')
        ax.errorbar(df.phase, df.rate, yerr=df.error, fmt='o', ms=3, color='#273952', lw=.85)
        ax.set_ylabel('Counts / s' if band == 'asm' else 'Counts / (s cm²)')
        ax.text(.02, .92, band.upper(), transform=ax.transAxes, ha='left', va='top', weight='bold')
        ax.spines[['right', 'top']].set_visible(False)
        x = phase/bat.half
        width = dt/(2*bat.p*bat.half)
        masks = [abs(x)+width < .18, (x-width >= -.65) & (x+width <= -.30),
                 (x-width >= .30) & (x+width <= .65),
                 (abs(x)-width >= 1.4) & (abs(x)+width <= 2.2)]
        _, means, estimates, errors = jackknife(y, w, masks, group)
        print(band, 'using BAT clock and width', means, estimates, errors, estimates[0]/errors[0])
    axes[0].legend(frameon=False, loc='upper left', bbox_to_anchor=(0, 1.25), ncol=3, fontsize=9)
    axes[1].set(xlabel='Orbital phase from the BAT eclipse center', xlim=(-.24, .24))
    fig.tight_layout(h_pad=.25)
    fig.savefig(ROOT/'hercules.png', dpi=140)
    pd.DataFrame(records).to_csv(ROOT/'hercules.csv', index=False, float_format='%.10g')


if __name__ == '__main__':
    plot()
