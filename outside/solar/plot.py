"""Registered image stacks and actual control-track precision near the Sun."""
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

HERE=Path(__file__).resolve().parent
navy, teal, amber = '#183759', '#077d76', '#ba4a22'
plt.rcParams.update({'text.color':navy,'axes.labelcolor':navy,'font.size':11,
                     'xtick.color':navy,'ytick.color':navy,'axes.edgecolor':'#c6d1de',
                     'axes.spines.top':False, 'axes.spines.right':False})
fig=plt.figure(figsize=(11.5,6.35),layout='constrained')
gs=fig.add_gridspec(2,3,width_ratios=[1,1,1.3],height_ratios=[1,.72],hspace=.09,wspace=.07)
fig.suptitle('HD 139139   /   SOHO observed three K2 dip windows',fontweight='bold',fontsize=17)
stacks=pd.read_csv(HERE/'stacks.csv').to_numpy().reshape(2,15,15)
for i,title in enumerate(['Nov 13–14  ·  44 frames','Nov 15–16  ·  65 frames']):
    a=fig.add_subplot(gs[0,i])
    a.imshow(stacks[i],extent=[-7.5,7.5,-7.5,7.5],origin='lower',vmin=-.45,vmax=.8,cmap='magma')
    a.add_patch(plt.Circle((0,0),2.5,color='white',fill=False,lw=1.2,ls='--'))
    a.set_xticks([-6,-3,0,3,6])
    a.set_yticks([-6,-3,0,3,6])
    a.set_xlabel('Pixel offset')
    a.set_title(title,fontweight='bold',fontsize=12)
    if i==0:a.set_ylabel('Pixel offset')
b=fig.add_subplot(gs[0,2])
ev=pd.read_csv(HERE/'contrasts.csv').query('buffer==0 and aperture=="r25"')
b.set_title('What the camera could measure',loc='left',fontweight='bold',fontsize=12)
for field,mark,color,name in [('nominal_loss','o',teal,'Illustrative loss at K2 depth'),('control_mad','s',amber,'Scatter on nearby tracks')]:
    b.plot(ev.event,ev[field],ls='none',marker=mark,color=color,label=name,ms=8)
b.vlines(ev.event,ev.nominal_loss,ev.control_mad,color='#b5c6d6',zorder=-1)
b.set(yscale='log',ylim=(.00015,22),xticks=ev.event,xlim=(24.5,27.5),xlabel='K2 event',ylabel='Detector counts per second')
b.grid(axis='y',color='#d5dee9',lw=.8)
b.legend(loc='center',frameon=True,fontsize=9,framealpha=1,edgecolor='white')
flux=pd.read_csv(HERE/'apertures.csv.gz').query('track==0').merge(pd.read_csv(HERE/'timeline.csv'))
events=pd.read_csv(HERE.parents[1]/'smear/events.csv')
for i,col in enumerate([gs[1,0],gs[1,1:]]):
    ax=fig.add_subplot(col)
    d=flux[flux.block==i]
    start=58071+2*i+2400000.5-2454833
    for r in events[events.event.isin(d.event)].itertuples():
        t=(r.bkjd-start)*24
        ax.axvspan(t-r.duration_hours/2,t+r.duration_hours/2,color='#f4dccc',alpha=.8)
        ax.text(t,40,str(r.event),ha='center',color=amber,fontweight='bold')
    ax.axhline(0,color='#98adbf',lw=1)
    ax.scatter((d.soho_bkjd-start)*24,d.r25,c=np.where(d.event==0,navy,amber),s=16)
    ax.set(xlim=((d.soho_bkjd.min()-start)*24-.3,(d.soho_bkjd.max()-start)*24+.3),
           ylim=(-23,50),xlabel='Barycentric hours from Nov '+str(14+2*i)+' · 2017')
    ax.set_title('Aperture count rate' if i==0 else 'Shading marks the published K2 durations',
                 loc='left',fontsize=11,fontweight='bold')
    if i==0:ax.set_ylabel('Counts / s')
fig.savefig(HERE/'soho.png',dpi=165)
