"""Show the paired test and the diagnostic split of the strongest individual endpoint."""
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

def draw():
    d=pd.read_csv(ROOT/'checked.csv').query("channel=='PDCSAP_FLUX'").sort_values('rank')
    events=pd.read_csv(ROOT/'late_pairs.csv').query("channel=='PDCSAP_FLUX' and kic==11361646 and quarter==14")
    m=pd.read_csv(ROOT/'missing_trips.csv').query('quarter==14')
    assert len(d)==8 and d.eligible.sum()==7 and not d.passes.any()
    assert len(events)==14 and len(m)==8
    fig,(a,b)=plt.subplots(1,2,figsize=(11.8,5.2),gridspec_kw={'width_ratios':[.95,1.3]})
    y=np.arange(len(d))
    a.set_xscale('log')
    a.axvspan(.001,.00625,color='#d7eee8')
    a.axvline(.00625,color='#117660',lw=1)
    a.text(.00225,3.55,'Required ≤ 0.00625',rotation=90,ha='center',va='center',color='#007867')
    a.scatter(d['rank'],y,s=52,color=BLUE)
    a.text(.03,7,'Only 5 trips',va='center',color='#6a7c8a',fontsize=10)
    a.set_yticks(y,[f"{s} → {r.split()[-1]}" for s,r in zip(d.origin,d.destination)])
    a.set(ylim=(7.55,-.65),xlim=(.001,1.25),xlabel='Upper rank fraction in quarters 9–17')
    a.tick_params(axis='y',length=0,pad=8)
    a.spines['left'].set_visible(False)
    a.set_title('Paired flashes at eight stars',loc='left',pad=18,fontsize=12,color=INK,weight='bold')
    b.axhline(0,color='#8396a6',lw=1)
    for x,g,color,marker,label in [(events.departure_sample,events,BLUE,'o','Arrival measured'),(m.departure_bkjd,m,GOLD,'D','Arrival missing')]:
        b.vlines(x,0,g.departure_z,color=color,lw=1.25,alpha=.72)
        b.scatter(x,g.departure_z,s=40,marker=marker,color=color,label=label,zorder=3)
        b.axhline(g.departure_z.mean(),color=color,lw=1,ls='--')
    b.set(xlabel='Predicted departure time in quarter 14 (BKJD)',ylabel='Three-exposure departure score',ylim=(-2.95,3.6))
    b.legend(loc='upper center',ncols=2,fontsize=9,frameon=False)
    b.set_title('Kepler-524 c → b     /     Departure alone',loc='left',pad=18,fontsize=12,color=INK,weight='bold')
    for ax in a,b:
        ax.spines[['top','right']].set_visible(False)
        ax.tick_params(colors=INK)
        ax.grid(axis='y',color='#e5ebef',linewidth=.6)
        ax.set_axisbelow(True)
    fig.subplots_adjust(left=.151,right=.98,bottom=.164,top=.744,wspace=.30)
    fig.text(.025,.924,'What if we only saw the departure?',fontsize=17,color=INK,weight='bold')
    fig.text(.026,.862,'For Kepler-524 in quarter 14, the mean score changed from +1.12 to −0.94 when the arrival could not be measured.',color=INK,fontsize=10.6)
    fig.savefig(ROOT/'departures.png',dpi=180)

if __name__=='__main__':draw()
