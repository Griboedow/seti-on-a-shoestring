"""Reproduce the delay and injection diagnostics from the published tables."""
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import PercentFormatter,FuncFormatter
import pandas as pd

root=Path(__file__).resolve().parent
lag=pd.read_csv(root/'short_lags.csv').query("name=='UX_Ari' and period=='late' and delay_us<544")
r=pd.read_csv(root/'power.csv')
c='#174b74'
a='#c04e22'
m='#62738a'
plt.rcParams.update({'font.size':10,'axes.titleweight':'bold','axes.titlelocation':'left',
    'axes.spines.right':False,'axes.spines.top':False,'axes.edgecolor':'#c6cfd7',
    'axes.labelcolor':'#384b5c','xtick.color':'#3e5061','ytick.color':'#3e5061'})
fig,(ax,bx)=plt.subplots(1,2,figsize=(11.4,4.7),gridspec_kw={'width_ratios':[1.27,1]})
fig.subplots_adjust(left=.085,right=.976,bottom=.22,top=.81,wspace=.31)
ax.set_title('UX Arietis  /  24 later visits',pad=14)
ax.set(xlabel='Absolute delay (μs)',ylabel='Pairs per 8 μs bin',xlim=(20,550),ylim=(0,30500))
ax.yaxis.set_major_formatter(FuncFormatter(lambda x,pos:f'{int(x):,}'))
for axis in [ax,bx]:
    axis.grid(axis='y',color='#e4eaef',linewidth=.75)
    axis.set_axisbelow(True)
    axis.tick_params(length=0,pad=6)
    axis.xaxis.labelpad=8
ax.axhline(lag.soft_first.mean(),ls=':',lw=1.6,color=m,label='Flat baseline, soft first')
ax.plot(lag.delay_us,lag.hard_first,'-',c=c,lw=2.7,label='Hard photon first')
ax.plot(lag.delay_us,lag.soft_first,'--',c=a,lw=1.9,label='Soft photon first')
y=lag.query('delay_us==52').soft_first.item()
ax.scatter([52],[y],s=52,facecolor='white',edgecolor=a,lw=2,zorder=3)
ax.annotate('Forecast 48–56 μs',xy=(57,y+300),xytext=(140,26400),color=a,
            arrowprops=dict(arrowstyle='-',color=a))
ax.legend(loc='center right',bbox_to_anchor=(1,.68),frameon=False,fontsize=9)
bx.set_title('Artificial signals  /  36 stars',pad=14)
bx.set(xlabel='Pairs added to each half of the survey',ylabel='Fraction of trials',ylim=(0,1.02))
bx.yaxis.set_major_formatter(PercentFormatter(1))
bx.set_xscale('log',base=2)
bx.set_xticks(r.pairs,labels=r.pairs)
for name,col,label in [('selected',m,'Chosen in first half'),('recovered',c,'Passed every check')]:
    bx.plot(r.pairs,r[name]/r.trials,marker='o',ms=5,lw=2.1,c=col,label=label)
bx.legend(frameon=False,loc='upper left',fontsize=9)
fig.text(.085,.932,'Short gaps recur in both time orders',size=16,weight='bold',color='#17374e')
fig.text(.085,.03,'NICER   /   Cross-detector photon pairs at 0.35–4 keV. The simulated delays have no added jitter.',c=m,fontsize=9)
fig.savefig(root/'timing.png',dpi=155,facecolor='white')
