"""Visualize the strongest early target, sensitivity and a stellar degeneracy."""
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from physics import ROOT

navy,teal,amber = '#243c54','#067d7e','#c15431'
plt.rcParams.update({'text.color':navy,'axes.labelcolor':navy,'xtick.color':navy,'ytick.color':navy,
                     'axes.spines.top':False,'axes.spines.right':False,'font.size':10})
fig,axs = plt.subplots(1,3,figsize=(12.8,3.8),layout='constrained')
p = pd.read_csv(ROOT/'pairs.csv')
r = p[p.kepid==5084942].iloc[0]
q = pd.concat([pd.read_csv(ROOT/f'{stage}_quarters.csv') for stage in ['early','late']])
ax = axs[0]
for j,(stage,c) in enumerate([('early',teal),('late',amber)]):
    w = q[(q.kepid==r.kepid)&((q.quarter>5)==(j==1))]
    ax.scatter(w.quarter,w.night,color=c,zorder=3)
    y,e = r['night_'+stage],r['error_'+stage]
    ax.fill_between([w.quarter.min()-.35,w.quarter.max()+.35],y-e,y+e,color=c,alpha=.12)
    ax.hlines(y,w.quarter.min()-.35,w.quarter.max()+.35,color=c,lw=2)
ax.axhline(r.bound,color=navy,ls='--',lw=1,label='Nominal limit')
ax.axhline(r.stress,color=navy,ls=':',lw=1,label='Stress limit')
ax.set(title='Kepler-475 b · diagnostic',xlabel='Quarter',ylabel='Night flux estimate (ppm)',
       xticks=range(2,10),ylim=(-60,150))
ax.legend(ncol=2,frameon=False,fontsize=8,loc='upper center')
a = pd.read_csv(ROOT/'impostors.csv')
s = a[a.model=='s0']
ax = axs[1]
for i,(y,label,c) in enumerate([(s.planet,'Planet',teal),(s.star,'Star',amber)]):
    xx = np.arange(3)+.36*i-.18
    ax.bar(xx,y,width=.35,label=label,color=c)
    for k,n in zip(xx,y):
        ax.text(k,n+.6,str(n),ha='center',color=c,fontsize=9)
ax.set(xticks=[0,1,2],xticklabels=['100','500','2,000'],xlabel='Simulated contrast (ppm)',
       title='Two-epoch passes out of 59',ylabel='Number of stars',ylim=(0,64))
ax.legend(frameon=False,fontsize=9)
ax = axs[2]
v = pd.read_csv(ROOT/'information.csv')
x = np.arange(1,len(v)+1)
ax.plot(x,np.sort(v.projected),color=navy,lw=2)
ax.axhline(5,color=amber,linestyle='--',lw=1,label='Five noise scales')
ax.set(xlabel='Targets ranked by separation',ylabel='Distance in noise units',yscale='log',
       title='Distinguishing the two at 500 ppm',ylim=(.0004,9))
ax.legend(frameon=False,fontsize=9,loc='upper left',bbox_to_anchor=(0.,.94))
fig.savefig(ROOT/'comparison.png',dpi=180)
