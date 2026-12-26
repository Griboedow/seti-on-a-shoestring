"""Show one flagged peak in each epoch and summarize peak selection."""
import numpy as np
import matplotlib.pyplot as plt
from audit import tables
from fetch import targets, ROOT
from measure import Series, baseline

DARK, BLUE, RED = '#213c51', '#117a82', '#bf5234'
plt.rcParams.update({'text.color':DARK,'axes.labelcolor':DARK,'xtick.color':DARK,'ytick.color':DARK,
                     'axes.spines.top':False,'axes.spines.right':False,'font.size':10})
fig,axes = plt.subplots(1,3,figsize=(12.2,3.8),width_ratios=[1,1,.95],layout='constrained')
data = tables('peaks').query('sign==1 and supported==1')
for ax,stage,title in zip(axes,['first','later'],['AP Col · sector 32','Proxima Centauri · sector 101']):
    e = data.query('stage==@stage and quality==512 and fast_flagged==0').nlargest(1,'excess').iloc[0]
    _,a,b = next(r for r in targets() if r[1].sector==e.sector and r[1].archive_tic==e.tic)
    s,f = Series(b),Series(a)
    k,_ = s.ix(e.cadence)
    base = np.median(s.flux[baseline(s,k)])
    t = (f.time-s.time[k])/60
    edge = (abs(t)>4)&(abs(t)<=30)&f.ok
    show = f.ok & (abs(t)<5)
    ax.plot(t[show],100*(f.flux[show]/np.median(f.flux[edge])-1),'o-',color=BLUE,ms=3,lw=1.2,label='20 s')
    for i in range(k-2,k+3):
        value = 100*(s.flux[i]/base-1)
        time = (s.time[i]-s.time[k])/60
        ax.hlines(value,time-.97,time+.97,color=RED if i==k else DARK,lw=3,
                  label='120 s, flag 512' if i==k else ('120 s' if i==k-1 else None))
    ax.set(title=title,xlabel='Minutes from peak bin',xlim=(-5,5))
    ax.axvspan(-1,1,color=RED,alpha=.065)
    ax.axhline(0,color=DARK,alpha=.22,lw=.8)
axes[0].set_ylabel('Aperture flux above local median (%)')
axes[0].legend(frameon=False,fontsize=8,loc='upper right')
ax = axes[-1]
ax.set_title('Peaks with fast support')
for j,(stage,label) in enumerate([('first','7 visits'),('later','9 visits')]):
    n0,n1 = data[data.stage==stage].groupby('quality').size().values
    ax.barh(j,n0,color=BLUE,height=.48,label='No slow flag' if not j else None)
    ax.barh(j,n1,left=n0,color=RED,height=.48,label='Slow flag 512' if not j else None)
    ax.text(n0/2,j,str(n0),ha='center',va='center',color='white',weight='bold')
    ax.text(n0+n1/2,j,str(n1),ha='center',va='center',color='white',weight='bold')
ax.set_yticks([0,1],['7 visits','9 visits'])
ax.set(xlabel='Positive peak count',ylim=(1.65,-.95))
ax.legend(loc='upper left',ncol=2,frameon=False,fontsize=8)
fig.savefig(ROOT/'flags.png',dpi=180)
