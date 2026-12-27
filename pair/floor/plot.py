"""Inspect the two constraints and the price of separating the scans."""
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
navy, teal, amber = '#183759', '#077d76', '#ba4a22'
plt.rcParams.update({'text.color':navy,'axes.labelcolor':navy,'font.size':11,
                     'xtick.color':navy,'ytick.color':navy,'axes.edgecolor':'#c6d1de',
                     'axes.spines.top':False, 'axes.spines.right':False})
fig,(ax,b,c) = plt.subplots(1,3,figsize=(12,4),layout='constrained')
fig.suptitle('LHS 1817   /   How steady is the faint side at 4.6 µm?',fontsize=16,fontweight='bold')
d = pd.read_csv(HERE/'target.csv')
m = d.M/d.scale
p = d.C/d.scale
for a in [ax,b,c]:
    a.set_axisbelow(True)
    a.grid(axis='y',color='#e4e9ef')
for q,tag,col,mark in [(1,'Bright side',navy,'o'),(-1,'Faint side',teal,'D')]:
    y = m+q*p
    yy = y-y.groupby(d.visit%2).transform('mean')
    ax.scatter(d.visit,yy,color=col,s=24,label=tag,marker=mark)
ax.axhline(0,color='#aebdcc',lw=1)
ax.set_xticks(np.arange(2,23,4))
ax.set(ylim=(-4,5.5),xlabel='Visit number',ylabel='Flux change (mJy)')
ax.set_title('First harmonic · 21 visits',loc='left',fontweight='bold')
ax.legend(frameon=False,fontsize=9,ncol=2,loc='upper center',handletextpad=.1,columnspacing=.8)
for a,key,file,title,label in [(b,'C_gain','signed','Same scans','Signed contrast'),
                              (c,'C_average','split','Separate scans','Mean cross-correlation')]:
    z = pd.read_csv(HERE/(file+'_corrected.csv')).set_index('star')
    t = z.loc[0,key]
    others = z.drop(0)[key]
    a.hist(others,bins=21,color='#8fa9c1')
    a.axvline(t,color=amber,lw=2)
    a.set_title(title,loc='left',fontweight='bold')
    a.set(xlim=(-.75,.75),xlabel=label,ylabel='Field stars' if a==b else '')
    a.set_ylim(top=1.27*a.get_ylim()[1])
    a.text(.03,.94,f'{(others>=t).sum()} of {len(others)} at least as high',transform=a.transAxes,
           va='top',color=amber,fontsize=10,bbox=dict(facecolor='white',edgecolor='none',pad=1.5))
fig.savefig(HERE/'floor.png',dpi=165)
