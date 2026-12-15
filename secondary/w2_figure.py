"""Compare W2 image and motion tests with the empirical field distributions."""
from pathlib import Path
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent
BLUE, RUST, GREEN, INK = '#2164a0', '#b35425', '#087967', '#182d42'
plt.rcParams.update({'font.size': 10, 'axes.spines.top': False, 'axes.spines.right': False,
                     'axes.labelcolor': INK, 'text.color': INK, 'axes.titlecolor': INK})


def run():
    d = pd.read_csv(ROOT / 'w2_image_tests.csv')
    m = pd.read_csv(ROOT / 'w2_leave_out.csv')
    m = m[(m.test=='old') & m.free_offset]
    temps = pd.read_csv(ROOT.parent / 'companion' / 'thermal.csv').query('star_K==3400').set_index('extra_K')
    fig, (a,b) = plt.subplots(1,2,figsize=(11.2,4.6))
    for ax in (a,b):
        ax.grid(axis='y',color='#dfe6ea',zorder=-1)
        ax.set_axisbelow(True)
        ax.set_yticks([0,.25,.5,.75,1.], ['0','25','50','75','100'])
        ax.set_ylim(-.012,1.015)
    colors = [BLUE,GREEN,RUST]
    levels = np.arange(1,96)/95
    for mul, color in zip([0., .01, .02],colors):
        f = d[(d['mode']=='main') & (d.injected==mul)]
        a.step(100*np.sort(f[~f.is_b].measured), levels, where='post', color=color, lw=2,
               label='Original' if not mul else f'+{int(mul*100)}% in pixels')
        if not mul:
            a.axvline(f[f.is_b].measured.item()*100, color=INK, ls='--', lw=1.6,label='HD 202410 B')
    for temp, color in zip([0,600,1000],colors):
        s = 0 if temp==0 else temps.loc[temp,'w2_fraction']
        b.step(100*(np.sort(m[~m.is_b].beta)+s), levels, where='post', color=color, lw=2,
               label='Original' if not temp else f'+{100*s:.1f}% ({temp} K)')
    b.axvline(100*m[m.is_b].beta.item(),color=INK,ls='--',lw=1.6,label='HD 202410 B')
    a.set_title('Southern neighbour, 4.7″ away',loc='left',fontweight='bold',pad=10)
    b.set_title('Stationary source at the 2010 position',loc='left',fontweight='bold',pad=10)
    a.set_ylabel('Cumulative fraction of 95 controls (%)')
    a.set_xlabel('Fitted neighbour / star (%)')
    b.set_xlabel('Stationary fraction from motion alone (%)')
    a.set_xlim(-2.2,4.1)
    b.set_xlim(-15,28)
    for ax in (a,b):
        handles, labels = ax.get_legend_handles_labels()
        ix = np.argsort([9 if label.startswith('HD') else j for j,label in enumerate(labels)])
        ax.legend([handles[j] for j in ix],[labels[j] for j in ix],loc='lower right',
                 frameon=True, edgecolor='white', facecolor='white', framealpha=.88,fontsize=9)
    fig.subplots_adjust(left=.085,right=.986,bottom=.228,top=.785,wspace=.16)
    fig.text(.085,.913,'How much stationary light could hide near HD 202410 B at 4.6 μm?',fontsize=15,
             fontweight='bold')
    fig.text(.085,.055,'The left panel uses image injections. The right adds the predicted centroid motion to control residuals. Negative estimates are allowed.',fontsize=9.4)
    fig.savefig(ROOT / 'w2.png',dpi=165,bbox_inches='tight',facecolor='white')
    plt.close(fig)


if __name__ == '__main__':
    run()
