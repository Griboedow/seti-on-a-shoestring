"""Show the broad feature and relative strength of the selected narrow peak."""
from align import ROOT,np,pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

navy='#183450';teal='#087d75';rust='#c05125'
plt.rcParams.update({'text.color':navy,'xtick.color':navy,'ytick.color':navy,
                     'axes.labelcolor':navy,'axes.edgecolor':'#c3d1db','font.size':10})
fig,(a,b)=plt.subplots(1,2,figsize=(11.,4.7),gridspec_kw={'width_ratios':[1.45,1.]})
fig.subplots_adjust(left=.077,right=.965,top=.75,bottom=.235,wspace=.265)
fig.text(.045,.895,'The candidate lies on a broad rise in radio power',size=18,weight='bold')
fig.text(.045,.827,'Green Bank   /   HIP 21090 and ten comparison scans   /   1,420.441066 MHz at the origin',size=11)
q=pd.read_csv(ROOT/'baseline.csv')
for i,g in q.groupby('scan'):
    a.plot(g.offset_hz/1000.,g.relative,color=navy if i==2722 else '#bdcad6',
           lw=2.2 if i==2722 else .8,zorder=3 if i==2722 else 1)
    if i==2722:
        u=g[g.catalogue>0]
        a.scatter(u.offset_hz/1000.,u.relative,s=11*u.catalogue,color=teal,zorder=4)
        a.scatter([0],[g.loc[g.offset_hz==0,'relative'].iat[0]],s=70,color=rust,zorder=5,edgecolor='white')
a.set_xlabel('Offset from catalogue frequency (kHz)')
a.set_ylabel('Power / local band median')
a.set_xlim(-180,180)
a.axhline(2.,color=navy,lw=.8,ls=':')
a.text(-168,2.1,'2 × median',fontsize=9)
a.text(34,3.54,'HIP 21090',fontsize=10,color=navy)
a.set_ylim(.4,4.)
other=pd.read_csv(ROOT/'offsets.csv')
for j,r in enumerate(other.sort_values('best').itertuples()):
    color=rust if r.is_target else teal
    b.hlines(j,0,r.best,color=color,alpha=.5,lw=2.)
    b.scatter([r.best],[j],color=color,s=41)
    b.text(r.best+.15,j,'Selected' if r.is_target else f'{r.best:.2f}',va='center',color=color,size=10)
b.set_xlim(0,6.6)
b.set_ylim(-.7,7.7)
b.set_xlabel('Local score after a ±10 Hz search')
b.set_yticks([])
b.spines['left'].set_visible(False)
for ax in (a,b):ax.spines[['right','top']].set_visible(False)
fig.text(.044,.064,'Dots mark occupied 2 kHz bins in the target scan. Six of seven comparable catalogue hits scored at least as high.',size=10)
fig.savefig(ROOT/'background.png',dpi=166)
