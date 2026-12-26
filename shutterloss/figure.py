import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from response import ROOT

navy,teal,amber = '#243c54','#067d7e','#c15431'
plt.rcParams.update({'text.color':navy,'axes.labelcolor':navy,'xtick.color':navy,'ytick.color':navy,
                     'axes.spines.top':False,'axes.spines.right':False,'font.size':10})
fig,axs = plt.subplots(1,2,figsize=(10,3.8),layout='constrained')
x = pd.read_csv(ROOT/'response.csv')
y = pd.read_csv(ROOT/'boundary.csv')
ax = axs[0]
for rate,c in [(1000,amber),(5000,teal),(20000,navy)]:
    w = x[(x.rate==rate)&(x.crowd==1)&(x.jitter==.005)&(x.duration==x.equiv)&(x.duration<=6)]
    ax.plot(w.duration,100*w.hits/w.trials,'o-',ms=4,color=c,label=f'{rate:,} electrons/s')
ax.set(title='Total blackout · original cut',xlabel='Duration (seconds)',ylabel='Accepted events (%)',ylim=(0,100))
ax.legend(loc='upper right',fontsize=8,frameon=False)
ax = axs[1]
v = y[(y.rate==20000)&(y.crowd==1)&(y.jitter==.005)&(y.equiv==2)]
for i,(k,c,title) in enumerate([('before',navy,'Original'),('after',teal,'Stricter neighbor')]):
    h = np.arange(4)+.34*i-.17
    ax.bar(h,100*v[k]/v.trials,color=c,label=title,width=.33)
    for j,value in zip(h,100*v[k]/v.trials):
        ax.text(j,value+.7,f'{value:.1f}' if value else '0',ha='center',color=c,fontsize=8)
ax.set_xticks(np.arange(4),['2 s','3 s','4 s','4 s\nsloped'])
ax.set(title='Same light loss · 20,000 electrons/s',ylabel='Accepted events (%)',ylim=(0,60))
ax.legend(frameon=False,fontsize=8)
fig.savefig(ROOT/'boundary.png',dpi=180)
