"""Visualize the field registration and the real donor-star response."""
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
ROOT=Path(__file__).resolve().parent
navy,teal,amber,grey='#193652','#007973','#ba481b','#52738e'
plt.rcParams.update({'text.color':navy,'axes.labelcolor':navy,'font.size':10,'axes.titleweight':'bold',
                     'xtick.color':navy,'ytick.color':navy,'axes.edgecolor':'#c6d1de',
                     'axes.spines.top':False,'axes.spines.right':False})
fig,(a,b)=plt.subplots(1,2,figsize=(11,4.4),gridspec_kw={'width_ratios':[1,1.55]},layout='constrained')
fig.suptitle('HD 139139    /    Independent checks of the faint companion model',fontweight='bold',fontsize=15)
d=pd.read_csv(ROOT/'comparison.csv')
d=d[(d.prf=='linear')&d.loo.notna()]
a.scatter(d.delta_x,d.delta_y,c=teal,alpha=.7,s=25,label='43 reference stars')
a.scatter([0],[0],marker='+',s=125,c=navy,label='Original estimate',linewidth=2)
a.grid(c='#d5dee9',zorder=-1,alpha=.6)
a.set_axisbelow(True)
a.set_aspect('equal')
a.set(xlabel='Column offset (pixel)',ylabel='Row offset (pixel)',xlim=(-.11,.11),ylim=(-.045,.175))
a.legend(fontsize=9,frameon=False,loc='center left',bbox_to_anchor=(0,.45))
a.set_title('Revised position of B',loc='left')
don=pd.read_csv(ROOT/'donors.csv').query("scenario=='donor'")
for j,r in enumerate(don.itertuples()):
    color=teal if r.sensitive else grey
    b.plot([r.q01_B,r.q99_B],[j,j],lw=3,c=color,alpha=.75,solid_capstyle='round')
    b.plot(r.expect_B,j,'o',c=color,ms=6)
    b.scatter(r.actual,j,c=amber,s=36,marker='D')
    b.text(1.84,j,f'{100*r.power:.0f}%',ha='right',va='center',color=color,fontsize=9)
b.set_yticks(range(len(don)),labels=don.epic.astype(str))
b.set(xlabel='Shape score on each common footprint',ylabel='Donor EPIC',xlim=(-.27,1.92),ylim=(7.55,-.65))
b.axvline(0,c='#cad7e4',lw=.8,zorder=-1)
b.set_title('Eight measured star images',loc='left')
b.text(1.84,-.83,'Recovery',ha='right',va='bottom',fontsize=9,color=grey)
from matplotlib.lines import Line2D
handles=[Line2D([],[],color=amber,linestyle='',marker='D',label='Measured'),Line2D([],[],color=teal,marker='o',label='B injections, 1st–99th percentiles'),Line2D([],[],color=grey,marker='o',label='Low sensitivity')]
b.legend(handles=handles,ncol=3,loc='upper center',bbox_to_anchor=(.47,-.15),frameon=False,fontsize=8.7,columnspacing=1.1)
fig.savefig(ROOT/'position.png',dpi=180)
