"""Display the independent halo searches and the earlier W3 profile."""
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from vista_data import ROOT


def run():
    d = pd.read_csv(ROOT / 'residual_maps.csv')
    old = np.load(ROOT.parent / 'companion' / 'profile.npz')
    cost = pd.read_csv(ROOT / 'old_cost.csv')
    ink, gray = '#192f42', '#46596b'
    plt.rcParams.update({'text.color':ink, 'axes.labelcolor':ink, 'axes.titleweight':'bold',
        'axes.edgecolor':'#c3cfd5', 'xtick.color':gray, 'ytick.color':gray, 'font.size':10})
    fig, axes = plt.subplots(1, 3, figsize=(13.1, 5.65))
    fig.subplots_adjust(left=.063, right=.978, top=.75, bottom=.205, wspace=.23)
    fig.text(.045, .909, 'Two surveys show weak residuals near the proposed neighbour', size=18, weight='bold')
    fig.text(.045, .835, 'Both optical and near-infrared peaks fall close to the Legacy model. The earlier W3 residual is closer to the star.', fontsize=11, color=gray)
    for ax, label, name in zip(axes[:2], ['PS1_red', 'VISTA'], ['Pan-STARRS1   i, z, y', 'VISTA   Y, J, Ks']):
        z = d.pivot(index='north', columns='east', values=label)
        img = ax.imshow(z, origin='lower', extent=[-1.55,1.55,-1.55,1.55], cmap='RdBu_r',
                        interpolation='bilinear', vmin=-2.6, vmax=2.6)
        ax.set_title(name, loc='left', pad=9)
        ax.set(xlim=(1.5, -1.5), ylim=(-1.5, 1.5), xticks=[1, 0, -1], yticks=[-1, 0, 1],
               xlabel='East of Legacy position (arcsec)')
        ax.scatter(0, 0, marker='+', s=130, linewidths=1.6, color='black')
        peak = d.loc[d[label].idxmax()]
        ax.scatter(peak.east, peak.north, marker='o', s=108, facecolors='none', edgecolors='white', linewidths=1.7)
    axes[0].set_ylabel('North of Legacy position (arcsec)')
    ax = axes[2]
    ax.set_title('WISE   12 µm, 2010', loc='left', pad=9)
    img2 = ax.imshow(old['loss'], extent=[-6.125,6.125,-6.125,6.125], origin='lower',
                     interpolation='bilinear', cmap='viridis_r', vmin=0, vmax=20)
    ax.contour(old['xx'], old['yy'], old['loss'], levels=[3, 7, 12], colors=['white'], linewidths=.7, alpha=.68)
    ax.set(xlim=(6, -6), ylim=(-6, 6), xticks=[4, 0, -4], yticks=[-4, 0, 4], xlabel='East of star (arcsec)')
    ax.set_ylabel('North of star (arcsec)')
    ax.scatter(0, 0, marker='*', s=130, linewidth=.5, color=ink, edgecolors='white')
    ax.text(-.7, .85, 'Star', fontsize=10, color=ink, weight='bold')
    for r in cost.query("motion == 'fixed'").itertuples():
        if r.reference == 'Legacy':
            ax.scatter(r.east_2010, r.north_2010, marker='+', s=90, linewidth=1.4, color='white')
        else:
            ax.scatter(r.east_2010, r.north_2010, marker='o', s=42, facecolor='none', edgecolors='white', linewidth=1.)
    ax.text(-.06, -4.85, 'Neighbour', color='white', fontsize=9.4, weight='bold')
    for a0, a1, im, label, ticks in [
            (.075, .62, img, 'Mean local contrast score     + Legacy position     ○ Map maximum', [-2,-1,0,1,2]),
            (.719, .959, img2, 'W3 fit cost above minimum', [0,5,10,15,20])]:
        c = fig.colorbar(im, cax=fig.add_axes([a0, .085, a1 - a0, .018]), orientation='horizontal', ticks=ticks)
        c.set_label(label, size=9.2, labelpad=3)
        c.ax.tick_params(labelsize=8, length=2)
    fig.savefig(ROOT / 'neighbor.png', dpi=150, facecolor='white')
    plt.close(fig)


if __name__ == '__main__':
    run()
