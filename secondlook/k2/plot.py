"""Plot the K2 period pileup and the two eclipses at Palomar."""
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

root = Path(__file__).resolve().parent
k = pd.read_csv(root/'k2.csv.gz')
stars = pd.read_csv(root/'context.csv')
r = stars[stars.roll].iloc[0]
src = stars.loc[stars.roll,'source_id'].item()
g = pd.read_csv(root/'gaia.csv').set_index('source_id').loc[src]
d = pd.read_csv(root/'photometry.csv.gz')
d = d[d.source_id==src]
ink = '#172d44'
rust = '#ac4928'
teal = '#087570'
plt.rcParams.update({'text.color':ink,'axes.labelcolor':ink,'axes.titlecolor':ink,
                     'xtick.color':ink,'ytick.color':ink,'font.size':11})
fig,(a,b) = plt.subplots(1,2,figsize=(11,4.9),gridspec_kw={'width_ratios':[1,1.3]})
fig.subplots_adjust(left=.075,right=.975,top=.75,bottom=.22,wspace=.31)
fig.text(.032,.9,'A real eclipse near the K2 pointing cycle',fontsize=19,weight='bold')
fig.text(.032,.84,'EPIC 228810481   /   K2 campaign 10   /   Gaia DR4   /   Palomar',fontsize=11,color=ink)
for ax in (a,b):
    ax.spines[:].set_visible(False)
    ax.tick_params(length=0,pad=6)
    ax.set_axisbelow(True)
    ax.grid(axis='y',color='#dce1e8')
a.set_title('K2 detections labeled J',loc='left',size=12,weight='bold',pad=10)
counts,edges = np.histogram(k.loc[k.training_label=='J','tce_period'],np.arange(.242,.24851,.0001))
a.set_yscale('log')
a.bar(24*(edges[:-1]+.00005),counts,width=.0021,color=ink)
a.axvline(24*r.tce_period,color=rust,lw=1.6)
a.text(24*r.tce_period+.003,300,'EPIC\n228810481',color=rust,va='top',fontsize=10,weight='bold')
a.set(xlim=(5.82,5.96),ylim=(.6,1000),yticks=[1,10,100,1000],yticklabels=['1','10','100','1,000'])
a.set_xlabel('Period (hours)',labelpad=9)
a.set_ylabel('Count per 8.64 seconds',labelpad=5)
b.set_title('Later ZTF measurements at the Gaia period',loc='left',size=12,weight='bold',pad=10)
b.axvspan(-.05,.05,color=rust,alpha=.12,lw=0)
for x in [-.25,.25,.75]:
    b.axvspan(x-.05,x+.05,color=teal,alpha=.09,lw=0)
for code,color in [('zg',teal),('zr',rust)]:
    z = d[d.filtercode==code]
    x = (z.dt*g.frequency-g.derived_primary_ecl_phase+.25)%1-.25
    b.scatter(x,z.dm,alpha=.53,lw=0,s=9,color=color,label=code[1]+' band')
b.axvline((g.derived_secondary_ecl_phase-g.derived_primary_ecl_phase)%1,ls='--',color=ink,lw=1.3)
b.set(xlim=(-.25,.75),xticks=[-.25,0,.25,.5,.75],ylim=(.40,-.22))
b.set_ylabel('Magnitude from median',labelpad=2)
b.set_xlabel('Cycles from predicted primary eclipse',labelpad=9)
b.legend(loc='lower center',frameon=False,ncol=2,fontsize=10,markerscale=2)
fig.text(.034,.04,'Shading marks the primary eclipse window and both quadratures. The dashed line marks the predicted secondary eclipse.',fontsize=10)
fig.savefig(root/'roll.png',dpi=180)
