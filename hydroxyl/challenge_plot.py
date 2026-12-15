"""Visualize detection sensitivity and the aliases of strong artificial lines."""
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
ROOT=Path(__file__).resolve().parent
BLUE='#186a87'
GOLD='#b65519'
INK='#19334a'
GRAY='#8794a2'

def draw():
    d=pd.read_csv(ROOT/'challenge_counts.csv')
    peaks=pd.read_csv(ROOT/'challenge_peaks.csv').query("mode=='bank'")
    assert len(d)==15 and len(peaks)==60
    fig,(a,b)=plt.subplots(1,2,figsize=(11.6,5.25),gridspec_kw={'width_ratios':[1.01,1]})
    for k,color,title,mark in [('known',INK,'True track supplied','^'),('bank',BLUE,'59,411 orbits','o'),('nominal',GOLD,'One orbit','s')]:
        x=d[d['mode']==k]
        a.plot(np.arange(len(x)),x.both,lw=2.2,ms=7,marker=mark,color=color,label=title,mfc='white' if k=='nominal' else color)
    a.set_xticks(np.arange(len(x)),x.amplitude)
    a.set(ylim=(-.6,12.7),xlabel='Integrated line power per exposure (noise units)',ylabel='Recovered lines out of 12')
    a.set_yticks(range(0,13,2))
    a.set_title('Recovery after both checks',loc='left',pad=14,fontsize=12,color=INK,weight='bold')
    a.legend(loc='upper left',fontsize=9,frameon=False)
    for mask,color,label,marker in [(~peaks.third_pass,GRAY,'Missed third pair test','x'),
               (peaks.third_pass&~peaks.june_pass,GOLD,'Passed third pairs only','o'),
               (peaks.both,BLUE,'Passed both checks','s')]:
        g=peaks[mask]
        b.scatter(g.fit_overlap,g.june_overlap,color=color,s=35,alpha=.86,label=label,marker=marker)
    b.axvline(.5,ls='--',color='#8c99a1',lw=1)
    b.text(.49,.85,'50% match',rotation=90,color='#617587',ha='right',va='center',fontsize=9)
    b.set(xlabel='Mean overlap during selection',ylabel='Mean overlap on the separate June date',xlim=(0,1.02),ylim=(-.045,1.06))
    b.set_title('All 60 peaks selected from the orbit bank',loc='left',pad=14,fontsize=12,color=INK,weight='bold')
    b.legend(loc='upper left',frameon=False,fontsize=8.6)
    for ax in a,b:
        ax.spines[['top','right']].set_visible(False)
        ax.tick_params(colors=INK)
        ax.grid(axis='y',color='#e5ebef',linewidth=.65)
        ax.set_axisbelow(True)
    fig.subplots_adjust(left=.077,right=.977,bottom=.18,top=.75,wspace=.265)
    fig.text(.028,.926,'HD 219134 b    /    A wrong orbit can look right on the same dates',fontsize=16,color=INK,weight='bold')
    fig.text(.029,.865,'We inserted 60 artificial radio lines in twelve groups of five. Each blind search kept five peaks, including aliases.',fontsize=10.4,color=INK)
    fig.text(.029,.035,'Each group reuses the measured noise. Overlapping points near zero on the right represent different orbits.',fontsize=9,color='#536478')
    fig.savefig(ROOT/'recovery.png',dpi=180)

if __name__=='__main__':draw()
