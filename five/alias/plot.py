"""Plot retained power and the velocity span bound for the fixed four dates."""
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
navy, teal, amber = '#183759', '#077d76', '#ba4a22'
plt.rcParams.update({'text.color':navy, 'axes.labelcolor':navy, 'font.size':11,
                     'xtick.color':navy,'ytick.color':navy,'axes.edgecolor':'#c6d1de',
                     'axes.spines.top':False, 'axes.spines.right':False})
d = pd.read_csv(HERE/'gain.csv')
v = pd.read_csv(HERE/'velocity.csv')
fig, (a,b) = plt.subplots(1,2,figsize=(11,4.7),layout='constrained')
fig.suptitle('C48   /   What can separate an orbit from Gaia scanning?',fontsize=16,fontweight='bold')
for ax in [a,b]:
    ax.set_axisbelow(True)
    ax.grid(axis='y',color='#e4e9ef')
a.set_title('Astrometry · 30 validation visits',loc='left',fontweight='bold')
x = np.arange(4)
y = d[d.code=='C48'].power.to_numpy()*100
bars = a.bar(x,y,color=[navy,navy,amber,navy],width=.59)
a.bar_label(bars,labels=['100%', '30.2%', '1.94%', '0.14%'],padding=4)
a.set_ylim(0,119)
a.axhline(20,color='#586d85',ls='--',lw=1)
a.text(3.43,22,'20% cut',ha='right',color='#586d85')
a.set_ylabel('Retained prediction power (%)')
a.set_xticks(x,['Original','5','7','9'])
a.set_xlabel('Highest added scan harmonic')
b.set_title('Velocity forecast · days 0, 32, 64, 96',loc='left',fontweight='bold')
t = np.linspace(0,5,201)
gap = np.maximum((32+2*t)/128, 1-(96-2*t)/131)
b.plot(t,11.4*np.cos(np.pi*gap),color=teal,lw=2.8)
b.set(xlim=(0,5.1),ylim=(3.5,9.7),xlabel='Allowed timing error per visit (± days)',ylabel='Velocity range (km/s)')
for i, sub in v.groupby('sigma_kms'):
    y = sub.threshold_kms.iloc[0]
    b.axhline(y,color=amber,ls='--',lw=1.5)
    b.text(.08,y+.13,f'1% threshold at σ = {i} km/s',color=amber)
obs = v.query('offset_days == 2').min_span_kms.iloc[0]
b.scatter(2,obs,s=40,zorder=3,color=teal)
b.annotate('Guaranteed span\n≥ 6.76 km/s',xy=(2,obs),xytext=(2.65,7.42),color=teal,
           arrowprops={'arrowstyle':'->','color':teal})
fig.savefig(HERE/'comparison.png',dpi=165)
