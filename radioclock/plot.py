"""Show the paired forecast and the independent area argument."""
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.ticker import FixedLocator

from forecast import HERE

data = pd.read_csv(HERE/'bounds.csv')
data = data[data.clock=='draws']
stars = pd.read_csv(HERE.parent/'energy/binary.csv')
shells = pd.read_csv(HERE/'shells.csv')
r = pd.read_csv(HERE/'disks.csv').query("reduction == 'QL' and ghz == 3").R_1e12_km.iloc[0]
blue, gold, dark = '#0a6370', '#ae531b', '#1d3145'
plt.rcParams.update({'text.color':dark,'axes.labelcolor':dark,'axes.edgecolor':'#c6cfd3',
                     'xtick.color':dark,'ytick.color':dark,'font.size':10,
                     'axes.spines.top':False, 'axes.spines.right':False})
fig, (a,b) = plt.subplots(1,2,figsize=(10.8,4.4))
fig.subplots_adjust(left=.085,right=.97,top=.81,bottom=.18,wspace=.31)
a.set_title('A   Two visits 3 h 43 min apart',loc='left',weight='bold',pad=23)
a.text(0,1.035,'Smallest rise across 12 dates in 2027',transform=a.transAxes,color='#516477')
x = np.arange(3)
for j,(name,color,label) in enumerate([('QL',blue,'Primary errors'),('wide',gold,'Wider errors')]):
    h = data[data.reduction==name].groupby('minutes').min_rise.min()
    pos = x + (j-.5)*.37
    a.bar(pos,h,width=.34,color=color,label=label,zorder=3)
    for i, v in enumerate(h):
        a.text(pos[i],v+.1,f'{v:.2f}',ha='center',color=color,size=9)
a.set_xticks(x,['±15','±30','±60'])
a.set_ylim(0,7.4)
a.set_ylabel('Minimum rise at 3 GHz (mJy)')
a.grid(axis='y',color='#e3e7ea')
a.set_xlabel('Allowed timing error per visit (minutes)')
a.legend(frameon=False,loc='upper right',fontsize=9)
b.set_title('B   Size of the variable source',loc='left',weight='bold',pad=23)
b.text(0,1.035,'If the change is at least 6.26 mJy',transform=b.transAxes,color='#516477')
x = np.geomspace(3e3,3e5,100)
b.set_xscale('log')
b.set_yscale('log')
b.set_ylim(1e10,5e14)
b.set_xlim(3000,300000)
b.axvspan(stars.R_WD_km.min(),stars.R_WD_km.max(),color='#e8dbcc')
b.axvspan(shells.R_outer_km.min(),shells.R_outer_km.max(),color='#d9eaeb')
b.plot(x,1e12*(r/x)**2,color=dark,lw=2.2)
b.axhline(1e12,color='#718391',ls='--',lw=1)
b.scatter(r,1e12,color=gold,s=40,zorder=5)
b.text(4.0e3,4e10,'White dwarf\nradii',color=gold,fontsize=9)
b.text(1.23e5,9e12,'Dipole shell\nouter radii',ha='center',color=blue,fontsize=9)
b.text(2.4e4,3.8e11,'42,642 km',ha='center',color=gold,fontsize=9)
b.set_ylabel('Brightness temperature (K)')
b.set_xlabel('Equivalent disk radius (km)')
b.yaxis.set_major_locator(FixedLocator(10.**np.arange(10,15)))
fig.savefig(HERE/'forecast.png',dpi=155,facecolor='white')
