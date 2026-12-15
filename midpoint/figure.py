"""Show the paired predictions and the cost of orbital timing errors."""
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from pathlib import Path
ROOT=Path(__file__).resolve().parent
def read(name):return pd.read_csv(ROOT/(name+'.csv'))

p=read('predictions')
d=read('validation')
q=read('power')
assert (p.tic==d.tic).all() and len(p)==16
ink='#172F47'
slate='#486176'
teal='#087D76'
clay='#B34D16'
blue='#356BB6'
grid='#DDE6EB'
plt.rcParams.update({'text.color':ink,'font.family':'DejaVu Sans','font.size':10,
                     'axes.labelcolor':slate,'xtick.color':slate,'ytick.color':slate,
                     'axes.spines.top':False,'axes.spines.right':False,
                     'axes.spines.bottom':False,'axes.spines.left':False})
fig,(a,b)=plt.subplots(1,2,figsize=(12.7,5.15),gridspec_kw={'width_ratios':[1.45,1]})
fig.subplots_adjust(left=.075,bottom=.19,right=.98,top=.75,wspace=.24)
fig.text(.032,.93,'No paired steps repeated in later binary orbits',fontsize=18,weight='bold')
fig.text(.032,.865,'4,519 TESS binaries     /     4,065 fitted     /     16 fixed predictions',fontsize=11,color=slate)
for ax in [a,b]:
    ax.set_axisbelow(True)
    ax.tick_params(length=0,pad=6)
    ax.grid(axis='y',color=grid,linewidth=.8)
a.set_title('A     Two later measurements per binary',loc='left',size=12,pad=12,weight='bold')
x=np.arange(1,17)
a.axhline(0,color=slate,lw=.8)
a.axhline(4,color=clay,lw=1,ls='--')
a.text(16.55,4.85,'Required for both later steps',ha='right',color=clay,fontsize=9)
a.scatter(x,p.joint,marker='o',s=30,c=clay,label='Early wide step',zorder=3)
a.scatter(x-.12,d.outer_joint,marker='o',s=32,c=blue,label='Later wide',zorder=3)
a.scatter(x+.12,d.inner_joint,marker='D',s=26,c=teal,label='Later narrow',zorder=3)
a.set(xlim=(.35,16.65),ylim=(-4.65,5.65),xticks=x,yticks=np.arange(-4,5,2))
a.set_ylabel('Mean step / estimated error',labelpad=9)
a.legend(loc='lower center',bbox_to_anchor=(.5,-.295),ncol=3,frameon=False,columnspacing=1.2,handlelength=1.)
a.set_xlabel('Rank by the weaker early edge',labelpad=8)
b.set_title('B     Artificial sources recovered out of 256',loc='left',size=12,pad=12,weight='bold')
for i,(case,name,color) in enumerate([('real','Real data',teal),('circular','Circular',blue),
                                     ('eccentric','Eccentric',slate)]):
    rows=q[(q['case']==case)&(q.amp>0)].sort_values('amp')
    v=rows.recovered.to_numpy()
    X=np.arange(4)+.245*(i-1)
    bars=b.bar(X,v,width=.22,color=color,label=name)
    b.bar_label(bars,padding=3,color=color,fontsize=9)
b.set(ylim=(0,91),yticks=[0,20,40,60,80],xticks=np.arange(4),
      xticklabels=['0.1%','0.3%','1%','3%'],xlim=(-.48,3.48))
b.set_xlabel('Added light as a fraction of the early median',labelpad=8)
b.legend(loc='lower center',bbox_to_anchor=(.5,-.295),ncol=3,frameon=False,columnspacing=1.,handlelength=1.)
fig.savefig(ROOT/'repeats.png',dpi=155,facecolor='white')
