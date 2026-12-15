"""Show how a mis-timed transit mask creates a positive matched-filter score."""
from pathlib import Path
import pandas as pd,numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ROOT=Path(__file__).resolve().parent
dark='#152e48';teal='#007b76';rust='#c5491e';blue='#37608c';fog='#e1e9ef'
a=pd.read_csv(ROOT/'sectors.csv')
b=pd.read_csv(ROOT/'control_tests.csv')
plt.rcParams.update({'font.size':10,'font.family':'DejaVu Sans','axes.spines.top':False,
        'axes.spines.right':False,'axes.labelcolor':dark,'text.color':dark,'axes.edgecolor':'#91a7b5',
        'xtick.color':dark,'ytick.color':dark,'axes.titleweight':'bold','axes.titlecolor':dark})
fig=plt.figure(figsize=(12.5,6.6))
fig.text(.07,.933,'TOI-1408 b   /   How a dimming became a brightening',weight='bold',size=19)
fig.text(.07,.881,'The assumed transit clock slipped by 12 hours. A model with only negative dips predicts the false peak.',size=12)
ax=fig.add_axes([.075,.24,.525,.52])
ax.axvspan(8.5,17.5,facecolor='#eaf3f7',zorder=-10)
x=np.arange(18)
ax.axhline(0,color='#869aa8',lw=1)
ax.set_xticks(x,a.sector.astype(str),fontsize=8.5)
ax.set_xlim(-.5,17.5);ax.set_ylim(-167,375)
ax.set_xlabel('TESS sector  ·  spacing shows observation order')
ax.set_ylabel('Estimated peak brightness (ppm)')
ax.set_title('A   Frozen phase, all 18 sectors',loc='left',pad=18)
ax.grid(axis='y',color=fog);ax.set_axisbelow(True)
ax.plot(x,a.observed,'o-',color=dark,lw=1.6,ms=5,label='Original')
ax.plot(x,a.prediction,'s--',color=rust,lw=1.5,ms=4.5,label='Negative transits alone')
ax.plot(x,a.added,'D-',color=teal,lw=1.2,ms=4.2,label='Corrected mask')
ax.text(13,342,'Reserved sectors',color=blue,ha='center',weight='bold',size=9)
ax.legend(frameon=False,loc='upper left',fontsize=9)
ax=fig.add_axes([.687,.24,.282,.52])
ax.set_title('B   The same test on 12 other stars',loc='left',pad=18)
dx=np.array([0,1.08,2.16])
piv=b.pivot(index='tic',columns='model',values='median_ppm')
values=piv[['original_quiet','original_dip','added_dip']].to_numpy()
jit=np.linspace(-.11,.11,len(piv))
for h,row in enumerate(values):
    ax.plot(dx+jit[h],row,color='#a5b7c5',lw=.8,alpha=.72)
for i,col in enumerate([blue,rust,teal]):
    xx=dx[i]+jit
    ax.scatter(xx,values[:,i],color=col,s=22,edgecolors='white',linewidths=.5,zorder=4)
    ax.hlines(np.median(values[:,i]),dx[i]-.24,dx[i]+.24,color=dark,lw=2.2,zorder=5)
    ax.text(dx[i],335,['0 pass','8 pass','0 pass'][i],color=col,ha='center',size=10,weight='bold')
ax.set_xticks(dx,['Unchanged','Add only\ndimmings','Correct the\nmask'],fontsize=9)
ax.set_ylim(-167,375);ax.set_xlim(-.45,2.61)
ax.set_ylabel('Median peak in reserved sectors (ppm)')
ax.axhline(0,color='#869aa8',lw=1);ax.grid(axis='y',color=fog);ax.set_axisbelow(True)
fig.text(.07,.086,'The corrected mask reduces the measured median from +172 to −11 ppm. Adding a real +172 ppm pulse then gives +166 ppm.',size=10.4,weight='bold')
fig.text(.07,.043,'TESS two-minute photometry   /   Korth et al. (2024) mean ephemeris   /   Bars in B show medians. Each line connects one control star.',size=9.4,color='#435f76')
fig.savefig(ROOT/'leakage.png',dpi=155,facecolor='white')
