"""Broad spectral control and held-out results at the same star."""
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np,pandas as pd
ROOT=Path(__file__).resolve().parent
ink='#10253D';grey='#526981';teal='#007B77';dark='#27559B';gold='#BD4A15'
plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False,
        'text.color':ink,'axes.labelcolor':ink,'xtick.color':grey,'ytick.color':grey,
        'axes.edgecolor':'#c1ccd1','axes.titleweight':'bold','axes.titlepad':11})
fig=plt.figure(figsize=(12,7.8))
fig.text(.06,.937,'HD 219134   /   Can we follow a signal for six months?',fontsize=20,weight='bold')
fig.text(.06,.889,'The broad hydrogen feature checks the direction of the correction. The narrow-line predictions face a separate test.',fontsize=11.4,color=grey)
q=pd.read_csv(ROOT/'broad_profiles.csv')
p=pd.read_csv(ROOT/'broad.csv').query('target')
for i,col in enumerate(('received','corrected')):
    a=fig.add_axes([.09+i*.46,.568,.398,.224])
    extent=np.ptp(p[['receiver_mhz','corrected_mhz'][i]])*1000
    a.set_title(['A    As recorded at Green Bank','B    After the velocity correction'][i],loc='left')
    for s,stars in q.groupby('session'):
        t=stars.groupby('mhz')[col].mean()
        a.plot((t.index-1420.)*1000,t.values,color=plt.cm.viridis(.055+.88*s/7),lw=1.5,alpha=.84)
    a.set(xlim=(200,675),ylim=(.7,5.08),xlabel='Frequency above 1420 MHz (kHz)')
    a.text(.03,.935,f'Peak span   {extent:.2f} kHz',transform=a.transAxes,va='top',weight='bold',color=ink)
    if i==0:a.set_ylabel('Relative power')
    a.grid(axis='y',alpha=.14)
b=fig.add_axes([.09,.16,.398,.244])
d=pd.read_csv(ROOT/'late.csv')
b.set_title('C    Twelve predictions in the later data',loc='left')
for body,c,mark,name in [('system',grey,'o','System'),('star',teal,'D','Star'),('b',dark,'s','Planet b'),('c',gold,'^','Planet c')]:
    v=d[d.frame==body]
    b.scatter(v.rank_on,v.rank_contrast,color=c,marker=mark,s=45,label=name,zorder=3)
b.set(xscale='log',yscale='log',xlim=(.001,1.35),ylim=(.001,1.35),
      xlabel='Target upper-tail fraction',ylabel='Contrast upper-tail fraction')
b.legend(loc='upper left',ncol=1,frameon=False,fontsize=8.5,handletextpad=.4)
b.fill_between([.001,.05/12],.001,.05/12,color='#c0e8e1')
b.text(.00125,.0056,'Required',fontsize=8.5,color=teal,weight='bold')
b.grid(alpha=.14)
a=fig.add_axes([.55,.16,.398,.244])
a.set_title('D    Best stellar prediction, one earlier date',loc='left')
v=pd.read_csv(ROOT/'ninth_scores.csv')
x=np.arange(7)
a.bar(x,v.score,color=[grey]*6+[gold],width=.66)
a.set(xticks=x,xticklabels=['1','2','3','4','5','6','Star'],ylabel='Single-scan score',
      ylim=(-2.33,2.52),xlabel='Time order on 2016 June 1')
a.axhline(0,color=ink,lw=.75)
a.text(2.5,-1.62,'Six comparison pointings',ha='center',color=grey,fontsize=9.6)
a.text(6,-2.16,'−1.77',ha='center',color=gold,weight='bold')
a.grid(axis='y',alpha=.14)
fig.text(.06,.034,'Top panels show eight session means. Peak spans use 24 individual target scans. The extra date was tested after the initial twelve predictions failed.',fontsize=9.3,color=grey)
fig.savefig(ROOT/'recovery.png',dpi=166,facecolor='white')
