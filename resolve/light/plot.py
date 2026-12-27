"""Plot the measured wing light against conditional recovery tests in both halves."""
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ROOT=Path(__file__).resolve().parent
navy,teal,amber,grey='#193652','#007973','#ba481b','#52738e'
plt.rcParams.update({'text.color':navy,'axes.labelcolor':navy,'font.size':11,'axes.titleweight':'bold',
                     'xtick.color':navy,'ytick.color':navy,'axes.edgecolor':'#c6d1de',
                     'axes.spines.top':False, 'axes.spines.right':False})
fig,(a,b)=plt.subplots(1,2,figsize=(11.5,4.7),layout='constrained')
fig.suptitle('HD 139139    /    Light outside the saturated column',fontweight='bold',fontsize=16)
d=pd.read_csv(ROOT/'placements.csv.gz')
s=pd.read_csv(ROOT/'sensitivity.csv')
for i,col in enumerate(['early','late','all']):
    tab=d[d[col+'_eligible']&(d['shift']>0)]
    for j,(z,c) in enumerate([(tab[col],grey),(tab[col]+tab[col+'_added'],teal)]):
        u,v,w=np.quantile(z,[.01,.5,.99])
        y=i+(j-.5)*.24
        a.plot([u,w],[y,y],lw=3,color=c,solid_capstyle='round')
        a.plot(v,y,'o',ms=7,c=c,label=(['No addition','A dimmed'][j] if i==0 else None))
    a.plot(s.actual[i],i,'D',color=amber,ms=7.5,label='Measured' if i==0 else None)
    a.text(s.actual[i]+.095,i,f'{s.actual[i]:+.3f}',va='center',color=amber,fontweight='bold',fontsize=9.5)
a.axvline(0,lw=1,color='#b5c5d5',zorder=-2)
a.set_title('1st–99th percentile of shifted trials',fontsize=12,loc='left')
a.set_yticks([0,1,2],labels=['Early','Late','All'])
a.set(ylim=(2.65,-.42),xlim=(-1.65,2.04),xlabel='Loss relative to published depths')
a.legend(loc='lower center',ncol=3,columnspacing=.8,handletextpad=.4,frameon=False,fontsize=9)
m=d[(d['shift']>0)&d.early_eligible&d.late_eligible]
for shift,c in [(0,grey),(1,teal)]:
    b.scatter(m.early+shift*m.early_added,m.late+shift*m.late_added,color=c,s=6,alpha=.17,linewidths=0)
b.scatter(d.early[0],d.late[0],color=amber,marker='D',s=80,edgecolor='white')
b.annotate('Measured',(d.early[0],d.late[0]),xytext=(1.34,-.53),arrowprops=dict(color=amber,arrowstyle='-'),color=amber,fontweight='bold',fontsize=10)
b.grid(color='#d6e0e9',linewidth=.65)
b.set_axisbelow(True)
b.set(xlabel='Early loss',ylabel='Late loss')
b.set_title('2,786 placements covering both halves',fontsize=12,loc='left')
fig.savefig(ROOT/'wings.png',dpi=180)
