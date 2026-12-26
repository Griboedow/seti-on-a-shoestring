"""One measured peak, then the geometric limit on a different signal."""
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from photons import ROOT,TIME

navy, teal, amber = '#243c54','#067d7e','#c15431'
plt.rcParams.update({'text.color':navy,'axes.labelcolor':navy,'xtick.color':navy,'ytick.color':navy,
                     'axes.spines.top':False,'axes.spines.right':False,'font.size':10})
fig,axs = plt.subplots(1,2,figsize=(10,3.8),layout='constrained')
a = axs[0]
x = pd.read_csv(ROOT/'nearby.csv')
s = pd.read_csv(ROOT/'photometry.csv').iloc[0]
for flag,color,lab in [(0,teal,'Quality 0'),(512,amber,'Quality 512')]:
    use = x.quality==flag
    a.errorbar((x.time[use]-TIME)*1440,(x.sap[use]/s.rate-1)*100,
               yerr=100*x.error[use]/s.rate,xerr=1,color=color,fmt='o',ms=4,label=lab)
a.axhline(0,color=navy,lw=.8,alpha=.4)
a.set(xlim=(-12,12),ylim=(-.23,1.1),title='Proxima Centauri · 1 May 2019',
      ylabel='Aperture flux above reference (%)',xlabel='Minutes from reported flare time')
a.legend(loc='upper left',frameon=False,fontsize=9)
a.text(2.6,.89,'+0.91%',va='center',color=amber,weight='bold')
d = pd.read_csv(ROOT/'geometry.csv').query('planet=="Proxima Cen b"')
a = axs[1]
a.fill_between(d.angle,.1,2000,where=(d.mas<6.8755)|(d.delay_s<10),color=navy,alpha=.09,
               label='Too close or too early')
for key,color,label in [('equal',teal,'Equal illumination'),('center',amber,'Central flare patch')]:
    y = d[key]*.2*np.pi*(39/2)**2
    a.plot(d.angle,y.where(y>0),color=color,lw=2.4,label=label)
a.axhline(25,color=navy,alpha=.55,lw=1,ls='--')
a.text(3,29,'25 photons',fontsize=8)
a.set(yscale='log',ylim=(.6,2000),xlim=(0,180),xticks=[0,30,60,90,120,150,180],
      title='Proxima b · hypothetical 39 m telescope',
      ylabel='Detected photons at unit yield',xlabel='Planet phase angle (degrees)')
a.legend(loc='lower left',frameon=False,fontsize=8)
fig.savefig(ROOT/'geometry.png',dpi=180)
