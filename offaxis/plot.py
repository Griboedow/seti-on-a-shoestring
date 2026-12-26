"""Which part of an optical pulse should have landed on the star's pixels?"""
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from matplotlib.colors import TwoSlopeNorm
from matplotlib.cm import ScalarMappable
import numpy as np
import pandas as pd

from camera import ROOT

d = pd.read_csv(ROOT/'pixels.csv')
dark,teal,light = '#183049','#027268','#617580'
plt.rcParams.update({'text.color':dark,'axes.labelcolor':dark,'xtick.color':dark,'ytick.color':dark,
                     'axes.spines.top':False,'axes.spines.right':False,'font.size':10})
fig = plt.figure(figsize=(11,6.6))
layout = fig.add_gridspec(3,4,height_ratios=[1,1,.65],left=.09,right=.925,
                         top=.87,bottom=.10,hspace=.29,wspace=.10)
norm = TwoSlopeNorm(0,-5,20)
for k in range(4):
    p = d[(d.kepid==5780885)&(d.roll==k)]
    for j,key in enumerate(['predicted','actual']):
        a = fig.add_subplot(layout[j,k])
        for r in p.itertuples():
            value = getattr(r,key)/r.noise
            a.add_patch(Rectangle((r.x-.5,r.y-.5),1,1,
                      fc=plt.cm.RdBu_r(norm(value)),ec='white',lw=.8))
        for r in p[p.optimal==1].itertuples():
            adjacent = set(zip(p[p.optimal==1].x,p[p.optimal==1].y))
            for u,v in [(1,0),(-1,0),(0,1),(0,-1)]:
                if (r.x+u,r.y+v) not in adjacent:
                    a.plot([r.x+.5*(u+v),r.x+.5*(u-v)],[r.y+.5*(v+u),r.y+.5*(v-u)],
                           color=teal,lw=2,solid_capstyle='projecting')
        a.set_xlim(p.x.mean()-4,p.x.mean()+4)
        a.set_ylim(p.y.mean()-3.4,p.y.mean()+3.4)
        a.set_aspect('equal')
        if j==0:
            a.set_title(f'Q{int(p.quarter.iloc[0])}    ·    channel {int(pd.read_csv(ROOT/"raw.csv").iloc[k].channel)}',fontsize=11)
        if k==0:
            a.text(-.06,.5,'Expected' if j==0 else 'Observed',transform=a.transAxes,
                   ha='center',va='center',rotation=90,fontsize=11,weight='bold')
        a.axis('off')
cb = fig.colorbar(ScalarMappable(norm=norm,cmap='RdBu_r'),cax=fig.add_axes([.927,.368,.012,.46]),
                  ticks=[-5,0,5,10,15,20],extend='both')
cb.ax.tick_params(labelsize=9)
fig.text(.087,.959,'Four flashes near Kepler-7',fontsize=16,weight='bold')
fig.text(.087,.918,'Change in each pixel divided by its scatter. The outlined stellar aperture was withheld from the fit.',color=teal)
for k,(tic,name) in enumerate([(5780885,'Kepler-7'),(6849046,'Kepler-491')]):
    a = fig.add_subplot(layout[2,k*2:k*2+2])
    x = pd.read_csv(ROOT/'joint.csv')
    r = x[(x.kepid==tic)&(x.model=='round')].iloc[0]
    a.barh([1,0],[r.expected,r.measured],height=.62,color=[dark,teal])
    a.set_xlim(0,24 if k==0 else 1.15)
    for i,val in zip([1,0],[r.expected,r.measured]):
        a.text(val+.016*a.get_xlim()[1],i,f'{val:.2f}',va='center',fontsize=10)
    a.set_title(f'{name}    ·    projection inside the aperture',fontsize=10,weight='bold',loc='left')
    a.set_yticks([1,0],['Expected','Observed'])
    a.spines[['left','bottom']].set_visible(False)
    a.tick_params(axis='y',length=0,labelsize=9)
    a.tick_params(axis='x',labelsize=9,colors=light)
    a.set_xlabel('Nominal noise scales',fontsize=9,color=light)
    if k==1:
        pos = a.get_position()
        a.set_position([pos.x0+.065,pos.y0,pos.width-.065,pos.height])
fig.savefig(ROOT/'spill.png',dpi=150)
