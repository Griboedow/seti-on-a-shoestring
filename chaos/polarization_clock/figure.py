"""Plot an archive pulse, a polarization cross-check and conditional search sensitivity."""
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from voltage import FS, HERE, records
from reduction import STEP

ink, muted, teal, ochre, grid = '#183049', '#50657C', '#007B75', '#B85824', '#DAE4EA'
plt.rcParams.update({'font.size': 10, 'axes.spines.top': False, 'axes.spines.right': False,
                     'axes.spines.left': False, 'axes.spines.bottom': False, 'text.color': ink,
                     'axes.labelcolor': muted, 'xtick.color': muted, 'ytick.color': muted,
                     'axes.titleweight': 'bold', 'axes.titlecolor': ink, 'axes.titlesize': 12})
fig, axes = plt.subplots(1, 3, figsize=(13.25, 4.65), gridspec_kw={'width_ratios': [1.32, 1, .9]})
fig.subplots_adjust(left=.06, right=.985, bottom=.22, top=.72, wspace=.34)
fig.text(.032, .91, 'FRB 121102   /   Looking for orthogonal polarization switches', size=18, weight='bold')
fig.text(.032, .845, 'Green Bank, 26 August 2017      •      Calibrated archive checks at left and center      •      Synthetic receiver tests at right',
         size=10.5, color=muted)
for ax in axes:
    ax.tick_params(length=0, pad=5)
    ax.set_axisbelow(True)
    ax.grid(axis='y', color=grid, lw=.8)

meta = records('archive_check.csv')
with np.load(HERE/'archive.npz') as data:
    span = data['11Q_span']
dt = float(next(r['bin_us'] for r in meta if r['pulse']=='11Q'))
i = span[0].real
p = (span[1]*np.exp(-1j*np.angle(span[1].sum()))).real
t = np.arange(len(i))*dt
ax = axes[0]
ax.set_title('11Q  /  Signed linear power', loc='left', pad=12)
ax.axhline(0, color=muted, lw=.8)
ax.plot(t, i/i.max(), color=ink, lw=2, label='Total I')
ax.plot(t, p/i.max(), color=teal, lw=1.6, marker='o', ms=2.3, label='Along mean axis')
ax.set(xlim=(0, t[-1]), ylim=(-.22, 1.12), xlabel='Time in archive window (µs)', ylabel='Fraction of peak I')
ax.legend(loc='upper right', frameon=False, handlelength=1.5, fontsize=9, borderaxespad=.12)

ax = axes[1]
ax.set_title('Integrated linear fraction', loc='left', pad=12)
x = np.arange(len(meta))
ax.axhline(.6, lw=1.3, ls='--', color=ochre)
ax.text(-.4,.64,'0.60  balanced-state ceiling', color=ochre, fontsize=9)
for k, color, label, mark in [('forward',teal,'Correct RM','o'), ('opposite', muted,'Reversed','x')]:
    ax.scatter(x, [float(r[k]) for r in meta], color=color, s=43, label=label, marker=mark)
ax.set(xticks=x, xticklabels=[r['pulse'] for r in meta], xlim=(-.55,4.55), ylim=(0,1.15),
       xlabel='Burst', ylabel='Linear power / I')
ax.legend(loc='center', bbox_to_anchor=(.5,.36), ncol=2, frameon=False, handletextpad=.15,
          fontsize=8.8, columnspacing=.7)

ax = axes[2]
ax.set_title('Injected clock recovered', loc='left', pad=12)
results = [r for r in records('sensitivity.csv') if r['arm']=='chaos' and int(r['width'])]
x = np.arange(len(results))
n = np.array([int(r['recovered']) for r in results])
ax.bar(x, n, color=teal, width=.6)
for j, val in enumerate(n):
    ax.text(j, val+.7, f'{val}/20', color=ink, ha='center', weight='bold')
ax.set(xticks=x, xticklabels=[f"{int(r['width'])*STEP/FS*1e6:.1f}" for r in results],
       yticks=[0,5,10,15,20], ylim=(0,23.5), xlabel='Injected cell width (µs)', ylabel='Five-burst trials')
fig.text(.032, .036, 'The ceiling assumes one fixed pair of orthogonal states, each carrying at least 20% of fluence. The weak 11C estimate can exceed one in noise.',
         color=muted, size=9)
fig.savefig(HERE/'clock.png', dpi=150, facecolor='white')
