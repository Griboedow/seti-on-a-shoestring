"""Consequence of treating coarse arrival times as intervals."""
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from clock_search import HERE

navy,teal,amber = '#243c54','#067d7e','#c15431'
plt.rcParams.update({'text.color':navy,'axes.labelcolor':navy,'xtick.color':navy,'ytick.color':navy,
                     'axes.spines.top':False,'axes.spines.right':False,'font.size':10})
fig,axs = plt.subplots(1,2,figsize=(10,3.8),layout='constrained')
x = pd.read_csv(HERE/'interval_trials.csv.gz')
y = pd.read_csv(HERE/'intervals.csv')
for i,(method,c,label) in enumerate([('old',amber,'Window edge'),('mid',teal,'Interval midpoint')]):
    w = x[(x.estimator==method)&(x.occupancy==.3)&(x.jitter==0)&(x.feasible==1)]
    grid = np.linspace(-2,6,81)
    axs[0].hist(w.drift.clip(-1.999,5.999),bins=grid,color=c,histtype='step',lw=1.6,label=label)
    q = y[(y.estimator==method)&(y.occupancy==.3)]
    p = np.arange(len(q))+.36*i-.18
    axs[1].bar(p,100*q.correct/q.trials,width=.35,color=c)
    for k,n in zip(p,q.correct):
        axs[1].text(k,n/16+.9,str(n),ha='center',color=c,fontsize=9)
axs[0].set(xlabel='Drift in 800 days (exposures, tails clipped)',ylabel='Number of forecasts',
           title='Stable simulated clock')
axs[0].axvspan(-1,1,color=teal,alpha=.065)
axs[0].legend(frameon=False,fontsize=9)
axs[1].set(xticks=[0,1,2],xticklabels=['0','0.12','0.40'],xlabel='Arrival jitter (exposures)',
           title='Correct transfers per 1,600 trials',ylabel='Correct transfers (%)',ylim=(0,100))
fig.savefig(HERE/'clocks.png',dpi=180)
