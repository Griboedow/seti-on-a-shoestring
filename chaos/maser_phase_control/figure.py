"""Plot the measured spectral geometry and a matched set of replay trials."""
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from capture import HERE,records,DF,data
from replay import background,modify
from receiver import forecast,on_grid

ink, muted, teal, amber, grid = '#16344D','#526D82','#007C72','#B45422','#DDE5EB'
plt.rcParams.update({'font.size':10,'text.color':ink,'axes.labelcolor':muted,'axes.titlecolor':ink,
                     'xtick.color':muted,'ytick.color':muted,'axes.spines.right':False,
                     'axes.spines.left':False,'axes.spines.top':False,'axes.spines.bottom':False,
                     'axes.titleweight':'bold','axes.titlesize':12})
fig,axs = plt.subplots(1,3,figsize=(14,5.25),gridspec_kw={'width_ratios':[1.12,1.,1.05]})
fig.subplots_adjust(left=.063,right=.981,top=.715,bottom=.215,wspace=.31)
fig.text(.032,.907,'W3(OH)   /   Two spectral flanks as phase references',size=19,weight='bold')
fig.text(.032,.835,'Green Bank, 6 February 2016    •    1665 MHz OH complex    •    Individual Fourier bins 358 Hz wide    •    Trial duration 179 ms per symbol',
         size=11,color=muted)
for ax in axs:
    ax.tick_params(length=0,pad=5)
    ax.set_axisbelow(True)
    ax.grid(axis='y',color=grid)

ax=axs[0]
ax.set_title('Measured cross-hand coherence',pad=16,loc='left')
pilot=records(HERE/'pilot.csv')
x=(np.arange(12)-5.5)*DF/1000
y=np.array([float(r['coherence']) for r in pilot])
ax.axvspan(-DF*.002,DF*.002,color='#DAF2EB')
ax.plot(x,y,color=muted,lw=1.5)
for ids,c in [(slice(4,8),teal),(slice(4),ink),(slice(8,12),ink)]:
    ax.scatter(x[ids],y[ids],c=c,s=38,zorder=3)
ax.text(-1.45,.946,'Flank',ha='center',color=ink)
ax.text(0,.946,'Center',ha='center',color=teal,weight='bold')
ax.text(1.45,.946,'Flank',ha='center',color=ink)
ax.set(xlim=(-2.18,2.18),ylim=(0,1.04),xlabel='Relative baseband frequency (kHz)',ylabel='Normalized magnitude')
ax.axhline(.3,ls='--',color=amber,lw=1.2)
ax.text(-2.05,.22,'Eligibility threshold',color=amber,fontsize=9)
d=data('A','W3')
ctrl=abs(d['cross'][:,1].mean(axis=0))/np.sqrt(np.prod(d['power'][:,1],axis=0))
ax.plot(x,ctrl,'o-',color=muted,lw=.8,ms=3)
ax.text(-2.05,.066,'Translated comparison',color=muted,fontsize=9)

ax=axs[1]
ax.set_title('Two disjoint frequency sets',pad=16,loc='left')
src,yy,base=background()
ax.plot([-51,51],[-51,51],color=grid,ls='--')
for arm,lab,col in [('map','Simulated map',amber),('sky','Observed',teal)]:
    v={s:(modify(0,arm,s,src[s],yy[s])[0][0] if arm=='map' else src[s][0]) for s in 'ABC'}
    model=forecast(v['A'],'long')
    a=np.rad2deg(np.concatenate([on_grid(v[s],base[0],'long',s,model) for s in 'BC']))
    ax.scatter(*a.T,s=12,alpha=.72,c=col,label=lab,linewidths=0)
ax.set(xlim=(-55,55),ylim=(-55,55),yticks=[-45,-30,-15,0,15,30,45],xticks=[-45,-30,-15,0,15,30,45],
       xlabel='Set 1 angle (degrees)',ylabel='Set 2 angle (degrees)')
ax.legend(frameon=False,loc='upper left',fontsize=9,handletextpad=.2)

ax=axs[2]
ax.set_title('Exact recovery in 64 replays',pad=16,loc='left')
results=records(HERE/'sensitivity.csv')
xx=np.arange(4)
for method,dx,col,label in [('long',-.19,ink,'179 ms'),('short',.19,teal,'11 ms')]:
    yy=[int(next(r['correct'] for r in results if r['arm']==arm and r['method']==method))
        for arm in ('map','eighty','half','fast_map')]
    ax.bar(xx+dx,yy,color=col,width=.35,label=label)
    for k,n in enumerate(yy):
        ax.text(xx[k]+dx,n+1.6,str(n),ha='center',color=col,weight='bold',size=9.5)
ax.set(xticks=xx,xticklabels=['100%','80%','50%','Rapid drift*'],ylim=(0,84),yticks=[0,16,32,48,64],
       xlabel='Modulated share of central cross product',ylabel='Correct clock and full test')
ax.legend(frameon=False,ncols=2,loc='upper center',fontsize=9)
fig.text(.032,.04,'* Rapid drift uses 100% modulation and prior line identification. With the original long-time coherence requirement, none of those 64 trials would enter the search.',
         color=muted,size=9.5)
fig.savefig(HERE/'curvature.png',dpi=150,facecolor='white')
