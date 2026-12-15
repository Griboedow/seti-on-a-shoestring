"""Plot laser transfer and later tests using only the public tables."""
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np,pandas as pd
ROOT=Path(__file__).resolve().parent
dark=pd.read_csv(ROOT/'dark.csv')
d=pd.read_csv(ROOT/'checked.csv')
leak=pd.read_csv(ROOT/'leakage.csv')
pick=leak[(leak.frame=='local')&(leak.setting=='current')]
assert len(pick)==9 and len(d)==48
assert (pick.reserved&(pick.minimum>=2)).sum()==3
assert (d.minimum>0).sum()==11 and not d.passed.any()
assert np.abs(d.adjusted_48-np.minimum(1,48*np.maximum(d.p_delay,d.p_velocity))).max()<1.e-10
blue,red,ink,muted,teal='#1260a9','#c75537','#182b40','#516a7b','#087d70'
plt.rcParams.update({'text.color':ink,'axes.labelcolor':ink,'xtick.color':muted,'ytick.color':muted,
                    'font.size':11,'axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':'#c6d1d8'})
fig,(a,b)=plt.subplots(1,2,figsize=(12,5.25),gridspec_kw={'width_ratios':[1.15,1]})
fig.subplots_adjust(left=.077,right=.962,bottom=.22,top=.76,wspace=.31)
fig.text(.032,.93,'A laser clock in the stellar channel',fontsize=19,weight='bold')
fig.text(.032,.86,'HARPS  /  A known reference signal vs. 48 predictions from planetary orbits',fontsize=12,color=muted)
a.set_title('HD 75289  •  fixed laser phase',loc='left',fontweight='bold',pad=11,fontsize=12)
x=np.arange(1,11)
for col,key,title in [(blue,'blue','500–575 nm'),(red,'red','600–680 nm')]:
    y=dark[key].values
    for j in range(0,len(y),2):
        a.plot(x[j:j+2],y[j:j+2],color=col,lw=1.6,label=title if not j else None)
    a.scatter(x[:-1],y[:-1],s=32,color=col,zorder=3)
    a.scatter(10,y[9],s=35,facecolor='white',edgecolor=col,lw=1.6,zorder=3)
a.axvspan(.5,2.5,color='#eff3f7',zorder=-1)
a.text(1.5,8.48,'25 GHz',ha='center',color=muted,fontsize=10)
a.text(6.6,8.48,'18 GHz',ha='center',color=muted,fontsize=10)
a.axhline(2,color=muted,lw=1,ls=':',alpha=.6)
a.set(ylabel='Projection in local noise units',xlabel='Exposure number  •  five pairs',xticks=x,xlim=(.5,10.5),ylim=(-.25,9.2))
a.legend(loc='upper left',bbox_to_anchor=(0.,-.25),ncol=2,frameon=False,borderaxespad=0,handlelength=1.5,fontsize=10)
a.annotate('Weak reference',xy=(10,1.35),xytext=(9.93,5.24),ha='right',fontsize=10,color=muted,
    arrowprops=dict(arrowstyle='->',connectionstyle='arc3,rad=-.2',color=muted))
b.set_title('13 planets  •  later nights',loc='left',fontweight='bold',pad=11,fontsize=12)
b.set_xscale('log')
b.set_yscale('log')
cut=.05/48.
b.fill_between([.00035,cut],.00035,cut,color='#c4e7de')
b.plot([.00035,cut,cut],[cut,cut,.00035],ls='--',color=teal,lw=1.3)
b.text(.0014,.00056,'Required for both ranks',color=teal,va='center',fontsize=9.6)
b.scatter(d.p_delay,d.p_velocity,c=muted,alpha=.72,s=27,edgecolors='none')
best=d.nsmallest(3,'adjusted_48')
b.scatter(best.p_delay,best.p_velocity,c=teal,s=42,edgecolors='white',lw=.8,zorder=3)
for j,(r,xy) in enumerate(zip(best.itertuples(),[(.00052,.0048),(.00058,.026),(.038,.0042)])):
    b.annotate(r.planet,xy=(r.p_delay,r.p_velocity),xytext=xy,fontsize=9.5,
        arrowprops=dict(arrowstyle='-',lw=.8,color=teal),va='center',color=teal)
b.set(xlabel='Upper rank among delays',ylabel='Upper rank after velocity shuffles',
      xlim=(.00035,1.35),ylim=(.00035,1.35))
b.grid(which='major',color='#dfe6ed',lw=.7)
b.set_axisbelow(True)
fig.text(.555,.049,'Lower is stronger. No prediction reached the box.',fontsize=10,color=muted)
fig.savefig(ROOT/'clocks.png',dpi=180,facecolor='white')
plt.close(fig)
