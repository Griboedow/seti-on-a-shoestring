"""Plot exposure fractions separately from the equal-target test."""
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import PercentFormatter
import numpy as np
import pandas as pd
from measure import ROOT,load

INK = '#182a42'
RED = '#ae3d2c'
BLUE = '#23658b'
GRAY = '#465b70'


def main():
    d = load().join(pd.read_csv(ROOT/'sample.csv').set_index('tic')[['period','btjd']].rename(
        columns={'btjd':'epoch'}),on='tic')
    phase = ((d.btjd-d.epoch)/d.period+.25)%1-.25
    bins = np.linspace(-.25,.75,51)
    effect = pd.read_csv(ROOT/'stars.csv')
    effect = effect[(effect.kind=='bit15')&(effect.eclipse=='primary')].dropna(subset=['delta_both'])
    effect = effect.sort_values('delta_both')
    decision = pd.read_csv(ROOT/'decision.csv').iloc[0]
    plt.rcParams.update({'font.size':11,'axes.edgecolor':'#7890a3','axes.labelcolor':INK,
                         'xtick.color':INK,'ytick.color':INK,'text.color':INK,
                         'font.family':'DejaVu Sans'})
    f = plt.figure(figsize=(11.6,6.),facecolor='white')
    f.text(.065,.925,'ZTF quality flags   /   Eclipses timed by TESS',fontsize=18,weight='bold')
    f.text(.065,.867,'A dip is a detection at least 10% below the median clean flux for the same object and filter.',
           fontsize=11,color=GRAY)
    a = f.add_axes([.081,.225,.435,.56])
    b = f.add_axes([.617,.225,.348,.56])
    for key,label,col in [('clean','Clean',BLUE),('bit15','Bit 15 only',RED)]:
        m = d.kind==key
        total = np.histogram(phase[m],bins=bins)[0]
        dips = np.histogram(phase[m&(d.flux<=.9)],bins=bins)[0]
        a.plot((bins[1:]+bins[:-1])/2,dips/total,label=label,color=col,lw=2.3)
    a.set_title('Dip rate by orbital phase',loc='left',fontsize=13,weight='bold',pad=10)
    a.set(xticks=[-.25,0,.25,.5,.75],xlim=(-.25,.75),
          xlabel='Orbital phase from the TESS primary eclipse',ylabel='Share of detections with a dip')
    a.set_ylim(0,min(1,a.get_ylim()[1]*1.18))
    a.legend(frameon=False,loc='upper center',fontsize=10)
    a.axvline(0,color=GRAY,ls=':',alpha=.6,zorder=0)
    a.axvline(.5,color=GRAY,ls=':',alpha=.6,zorder=0)
    x = np.arange(1,len(effect)+1)
    b.bar(x,effect.delta_both,color=np.where(effect.delta_both>0,RED,BLUE),width=.87,zorder=2)
    b.axhline(0,lw=1,color=INK)
    b.axhline(decision['mean'],color=INK,ls='--',lw=1.6,zorder=3)
    b.set(xlim=(0,len(effect)+1),ylim=(-1.05,1.05),
          xlabel=f'{len(effect)} eligible binaries, sorted by difference',
          ylabel='Dip rate difference')
    b.set_title('Bit 15 only, by target',loc='left',fontsize=13,weight='bold',pad=10)
    for ax in (a,b):
        ax.yaxis.set_major_formatter(PercentFormatter(1,0))
        ax.spines[['top','right']].set_visible(False)
        ax.grid(axis='y',color='#d9e3eb',lw=1,zorder=0)
        ax.set_axisbelow(True)
    f.text(.065,.066,'Left, clean and bit 15 detections. Right, primary eclipse and quarter-cycle controls. The dashed line marks',
           fontsize=10.4,color=GRAY)
    f.text(.065,.030,f'the equally weighted mean difference of {decision["mean"]*100:+.1f} percentage points. Bit 15 warns of poor image calibration.',
           fontsize=10.4,color=GRAY)
    f.savefig(ROOT/'flags.png',dpi=145,metadata={'Software':'matplotlib'})


if __name__=='__main__':
    main()
