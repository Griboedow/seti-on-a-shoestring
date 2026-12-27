"""Visualize the sensitivity to an uncertain shadow velocity."""
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import PercentFormatter
import numpy as np
import pandas as pd

root = Path(__file__).resolve().parent
s = pd.read_csv(root/'speeds.csv')
m = pd.read_csv(root/'mismatch.csv')
colors = ['#047472','#a74e17','#334760']
ink = '#172d44'
plt.rcParams.update({'text.color':ink,'axes.labelcolor':ink,'axes.titlecolor':ink,
                     'xtick.color':ink,'ytick.color':ink,'font.size':11})
fig,(a,b) = plt.subplots(1,2,figsize=(11,4.9),gridspec_kw={'width_ratios':[1.45,1]})
fig.subplots_adjust(left=.085,right=.98,top=.75,bottom=.22,wspace=.27)
fig.text(.033,.905,'An ordinary transit can mimic extra light',fontsize=19,weight='bold')
fig.text(.033,.842,'HD 189733 b   /   ESPRESSO   /   11 and 31 August 2021',fontsize=11,color=colors[2])
for ax in (a,b):
    ax.spines[:].set_visible(False)
    ax.tick_params(length=0,pad=6)
    ax.set_axisbelow(True)
    ax.grid(axis='y',color='#dce1e8')
    ax.yaxis.set_major_formatter(PercentFormatter(1,decimals=0))

a.set_title('Inferred fraction of blocked light restored',loc='left',size=12,weight='bold',pad=10)
a.axhline(0,color='#8996a3',linewidth=1)
a.axvline(3.05,color='#8996a3',linestyle=':',linewidth=1.5)
for i,(k,label) in enumerate([('train','Fe I, 11 Aug'),('test','Ni I + Ti I, 31 Aug')]):
    y,err = s[k],s[k+'_error']
    a.fill_between(s.speed,y-err,y+err,color=colors[i],alpha=.12,lw=0)
    a.plot(s.speed,y,color=colors[i],label=label,linewidth=2,marker='o',ms=3)
a.plot(s.speed,s.test_clean,ls='--',color=colors[2],label='Ordinary model, 31 Aug',linewidth=1.6)
a.set(xlim=(2.7,3.6),xticks=[2.7,2.9,3.05,3.2,3.4,3.6],ylim=(-.31,.31))
a.set_xlabel('Assumed projected speed (km/s)',labelpad=9)
a.legend(loc='upper left',frameon=False,fontsize=9)
b.set_title('False passes across both nights',loc='left',size=12,weight='bold',pad=10)
sel = m[(m.generated==3.05)&(m.added==0)]
xs = np.arange(len(sel))
height = sel.passed/sel.draws
b.bar(xs,height,width=.6,color=colors[2])
for x,h in zip(xs,height):
    b.text(x,h+.033,f'{h:.1%}',ha='center',weight='bold')
b.set(xticks=xs,xticklabels=['3.05','3.30','3.50'],ylim=(0,1.01),yticks=np.linspace(0,1,5))
b.set_xlabel('Assumed projected speed (km/s)',labelpad=9)
fig.text(.033,.035,'Bands show one block error. Controls use 3.05 km/s with no added light. Each bar uses the same 2,048 draws.',fontsize=10)
fig.savefig(root/'rotation.png',dpi=180)
