"""Summary of assignment, relative phase and forecast coverage."""
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from read import HERE,records
from compare import contribution

ink, teal, amber, gray, grid = '#183049','#00796E','#BC5629','#566D84','#DFE7EC'
plt.rcParams.update({'font.size':10,'text.color':ink,'axes.labelcolor':gray,'axes.titlecolor':ink,
                     'xtick.color':gray,'ytick.color':gray,'axes.spines.right':False,
                     'axes.spines.left':False,'axes.spines.top':False,'axes.spines.bottom':False,
                     'axes.titleweight':'bold','axes.titlesize':12})
fig,axs = plt.subplots(1,3,figsize=(14.5,5.25),gridspec_kw={'width_ratios':[1.04,1.05,1.1]})
fig.subplots_adjust(left=.121,right=.98,top=.712,bottom=.235,wspace=.36)
fig.text(.032,.907,'Arecibo   /   Matching a giant pulse to its own scattered tail',size=19,weight='bold')
fig.text(.032,.835,'PSR B1937+21    •    Two observing dates    •    327 and 352 MHz    •    188 held-out pulses    •    Delays of 448–608 µs',
         size=11,color=gray)
for ax in axs:
    ax.tick_params(length=0,pad=5)
    ax.set_axisbelow(True)

ax=axs[0]
ax.set_title('Which tail belongs to which pulse?',pad=16,loc='left')
row=next(r for r in records('pairing.csv') if r['window']=='near' and r['mjd']=='0')
extra=records('controls.csv')[0]
hits=[int(float(r)) for r in (row['field'],row['magnitude'],extra['rigid'],row['weighted'],row['flat'])]
ys=np.arange(4,-1,-1)
ax.barh(ys,hits,color=[teal,ink,gray,gray,gray],height=.62)
ax.axvline(47,color=amber,linestyle='--',lw=1.5)
ax.text(48,4.59,'Chance',color=amber,fontsize=9)
for k,n in zip(ys,hits):
    ax.text(n-1.6,k,str(n),ha='right',va='center',color='white',weight='bold')
ax.set(yticks=ys,yticklabels=['Complex field','Magnitude only','Single lag','Weighted power','Total power'],
       xlim=(0,86),ylim=(-.6,4.95),xticks=[0,20,40,60,80],xlabel='Correct assignments out of 94 pairs')
ax.grid(axis='x',color=grid)

ax=axs[1]
ax.set_title('Phase relative to the prompt',pad=16,loc='left')
with np.load(HERE/'observed.npz') as data:
    x=data['field']
edges=np.linspace(-180,180,13)
ax.axvspan(-90,90,color='#E4F3F0')
for k,c,lab in [(2,teal,'Scattered tail'),(5,gray,'Earlier control')]:
    phi=np.angle(contribution(x[:,0],x[:,k]),deg=True)
    y,_=np.histogram(phi,edges)
    ax.stairs(y,edges,color=c,label=lab,lw=2.2,baseline=None)
ax.set(xlim=(-180,180),ylim=(0,48),xticks=[-180,-90,0,90,180],xlabel='Phase difference (degrees)',ylabel='Pulses per 30° bin')
ax.grid(axis='y',color=grid)
ax.legend(frameon=False,loc='upper center',ncols=2,fontsize=8.6,handlelength=1.3,columnspacing=1.2,handletextpad=.45)

ax=axs[2]
ax.set_title('Time since calibration',pad=16,loc='left')
times=records('times.csv')
for i,r in enumerate(records('layout.csv')):
    here=[q for q in times if q['mjd']==r['mjd'] and q['group']==r['group']]
    tr=np.array([float(q['utc_s']) for q in here if q['role']=='train'])
    va=np.array([float(q['utc_s']) for q in here if q['role']=='test'])
    for j,(t,c,label) in enumerate([(tr,gray,'Calibration'),(va,teal,'Held out')]):
        ax.plot(t-tr[-1],np.full(len(t),7-i),linestyle='none',marker='|',ms=10,mew=1.45,color=c,
                label=label if i==0 else None)
ax.axvline(0,color=ink,lw=.8,alpha=.7)
ax.axhline(3.5,color=grid,lw=1)
ax.set(xlim=(-18.5,27),ylim=(-.6,8.8),xticks=[-10,0,10,20],yticks=[5.5,1.5],
       yticklabels=['MJD\n58245','MJD\n58298'],xlabel='Seconds from last calibration pulse')
ax.legend(frameon=False,loc='upper right',ncols=2,fontsize=8.8,handlelength=1.3,columnspacing=1.1,handletextpad=.35)
ax.grid(axis='x',color=grid)
fig.text(.032,.05,'The shaded phase interval corresponds to a positive projection. Each row at right has its own calibration. The time spans show how long we sampled each forecast.',
         color=gray,size=9.6)
fig.savefig(HERE/'reference.png',dpi=150,facecolor='white')
