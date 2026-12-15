"""Plot measured depths and the power of the secondary photon measurement."""
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from retrieve import ROOT

s = pd.read_csv(ROOT/'results.csv').set_index('series')
q = pd.read_csv(ROOT/'refit.csv').query("series == 'joint'").groupby('multiplier').refit_hit.sum()
blue,red,grey,navy = '#086f77','#c55230','#687786','#182d41'
fig,axs = plt.subplots(1,2,figsize=(11.8,4.7),gridspec_kw={'width_ratios':[1.4,1]})
fig.subplots_adjust(top=.74,bottom=.22,left=.145,right=.96,wspace=.31)
fig.text(.032,.915,'Did the camera see the dips twice?',fontsize=19,weight='bold',color=navy)
fig.text(.032,.85,'HD 139139    /    K2 Campaign 15    /    28 published events    /    4,308 time placements',fontsize=11,color=grey)
ax=axs[0]
ax.set_title('Recovered fraction of published depth',loc='left',color=navy,fontsize=12,weight='bold',pad=10)
ax.axvline(0,color=grey,lw=1)
ax.axvline(1,color=blue,lw=1,ls='--',alpha=.7)
keys = ['target','target_raw','joint','masked','virtual']
for j,k in enumerate(keys):
    row=s.loc[k]
    ax.errorbar(row.scale,4-j,xerr=row.scatter_at_zero,marker='o',ms=7,lw=2,capsize=4,color=blue if j<2 else red)
    ax.text(3.12,4-j,f'{row.scale:+.2f}',ha='right',va='center',color=navy)
ax.set_yticks(range(4,-1,-1),['Direct image','Direct, raw','Both banks','Masked rows','Virtual rows'])
ax.set_xlim(-2.8,3.3)
ax.set_xticks(range(-2,3))
ax.set_ylim(-.6,4.6)
ax.set_xlabel('0 = no loss of light      1 = nominal loss',color=grey,labelpad=8)
ax=axs[1]
ax.set_title('Sensitivity of both banks together',loc='left',color=navy,fontsize=12,weight='bold',pad=10)
ax.bar(range(len(q)),q/256*100,color=[grey,red,blue,blue],width=.62)
for j,n in enumerate(q):
    ax.text(j,n/256*100+4,f'{n} / 256',ha='center',color=navy,fontsize=10)
ax.set_xticks(range(4),['None','1×','3×','10×'])
ax.set_yticks([0,25,50,75,100],['0%','25%','50%','75%','100%'])
ax.set_ylim(0,116)
ax.set_xlabel('Depth of artificial dips',color=grey,labelpad=8)
for ax in axs:
    ax.spines[['left','right','top']].set_visible(False)
    ax.spines['bottom'].set_color('#cfd6dd')
    ax.tick_params(length=0,pad=6,colors=navy)
fig.text(.032,.035,'Bars on the left show robust scatter across time shifts. Recoveries on the right use the original top 1% score threshold with refitted masks.',fontsize=9.6,color=grey)
fig.savefig(ROOT/'readout.png',dpi=155,facecolor='white')
