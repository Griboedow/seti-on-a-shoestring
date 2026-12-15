"""Visualize the terrestrial residual spectrum and the frozen test on pi Men c."""
from pathlib import Path
import numpy as np,pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ROOT=Path(__file__).resolve().parent
spec=pd.read_csv(ROOT/'men_spectra.csv')
late=pd.read_csv(ROOT/'results/pi_Men_c_late.csv')
p=pd.read_csv(ROOT/'men_predictions.csv')
ink='#10253D';grey='#526981';teal='#007B77';dark='#27559B';gold='#BD4A15'
plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False,
        'text.color':ink,'axes.labelcolor':ink,'xtick.color':grey,'ytick.color':grey,
        'axes.edgecolor':'#c1ccd1','axes.titleweight':'bold','axes.titlepad':11})
fig=plt.figure(figsize=(12,7.15))
fig.text(.065,.934,'π Men c   /   Five peaks that followed the wrong clock',fontsize=20,weight='bold')
fig.text(.065,.882,'213 nights with HARPS   •   106 nights for discovery, 107 for validation',fontsize=12,color=grey)
a=fig.add_axes([.09,.55,.87,.23])
a.set_title('A    The same pattern returns in the observatory frame',loc='left')
for k,c,label in [('early',dark,'Early mean'),('late',gold,'Late mean')]:
    a.plot(spec.air_A,spec['ground_'+k],c=c,lw=1.3,alpha=.86,label=label)
a.legend(loc='lower left',ncol=2,frameon=False,bbox_to_anchor=(.58,.95))
a.set(xlim=(5966,5980),ylabel='Mean filter response',xlabel='Observatory-frame air wavelength (Å)')
a.grid(axis='y',alpha=.14)
a.text(.985,.06,'r = 0.989',ha='right',va='bottom',transform=a.transAxes,weight='bold',
       bbox=dict(facecolor='white',edgecolor='none',alpha=.90))
b=fig.add_axes([.09,.155,.39,.24])
b.set_title('B    Does the planet’s timing matter?',loc='left')
x=np.arange(1,6)
b.scatter(x-.07,late.p_wave,marker='o',label='Wavelength rank',c=dark,s=37)
b.scatter(x+.07,late.p_shuffle,marker='D',label='Velocity shuffle',c=gold,s=35)
b.axhline(.05/80,c=grey,ls='--',lw=1)
b.text(4.99,.00073,'0.05 / 80',color=grey,ha='right',fontsize=9)
b.set(xticks=x,xlim=(.5,5.5),yscale='log',ylim=(.00035,1.48),ylabel='Upper-tail fraction',xlabel='Original peak rank')
b.legend(loc='lower left',frameon=False,bbox_to_anchor=(0,0.045),fontsize=8.5)
b.grid(axis='y',alpha=.15)
d=fig.add_axes([.57,.155,.386,.24])
d.set_title('C    Predicting night-to-night residuals',loc='left')
for i,(k,c,title) in enumerate([('ground',teal,'Observatory'),('stellar',dark,'Star'),('reverse',grey,'Reversed')]):
    v=p[p.frame==k].sort_values('rank')
    d.bar(x+.245*(i-1),v.correlation,.218,color=c,label=title)
d.set(xticks=x,xlim=(.5,5.5),ylim=(0,.88),xlabel='Original peak rank',ylabel='Prediction correlation')
d.legend(loc='upper center',frameon=False,ncol=3,fontsize=8.5,columnspacing=1.0,handlelength=1.)
d.grid(axis='y',alpha=.14)
fig.text(.06,.029,'Each prediction in C uses the early spectrum in one reference frame, sampled at the later planet-track wavelengths. All three are retrospective controls.',fontsize=9,color=grey)
fig.savefig(ROOT/'men.png',dpi=166,facecolor='white')
