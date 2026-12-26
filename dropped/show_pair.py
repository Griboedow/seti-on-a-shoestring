"""Restored Kepler-718 images and the stellar footprint at their fitted brightness."""
import matplotlib.pyplot as plt
from matplotlib.colors import Normalize
from matplotlib.patches import Rectangle
from matplotlib.cm import ScalarMappable
import pandas as pd
import numpy as np
from acquire import ROOT

DARK = '#203849'
plt.rcParams.update({'text.color':DARK,'axes.labelcolor':DARK,'xtick.color':DARK,
                     'ytick.color':DARK,'font.size':10})
df = pd.read_csv(ROOT/'second_pixels.csv').query('kepid==7849854')
fig,axs = plt.subplots(2,3,figsize=(9.0,5.6),layout='constrained')
for j,(cad,g) in enumerate(df.groupby('cadence')):
    for i,name in enumerate(['observed','expected','residual']):
        ax = axs[j,i]
        z = g[name] if i<2 else (g.observed-g.expected)/g.scatter
        norm = Normalize(-2,31) if i<2 else Normalize(-7,7)
        cmap = plt.get_cmap('viridis' if i<2 else 'RdBu_r')
        for r,v in zip(g.itertuples(),z):
            ax.add_patch(Rectangle((r.x-.5,r.y-.5),1,1,facecolor=cmap(norm(v)),
                                  edgecolor='white',linewidth=1.5 if r.optimal else .3))
            if abs(v)>2.0 or r.optimal:
                color = 'white' if ((v<17 and i<2) or (abs(v)>4 and i==2)) else '#122739'
                ax.text(r.x,r.y,f'{v:.1f}',fontsize=9,color=color,ha='center',va='center')
        ax.set(xlim=(g.x.min()-.55,g.x.max()+.55),ylim=(g.y.min()-.55,g.y.max()+.55),
               aspect='equal',xticks=[],yticks=[])
        if i==0:
            ax.set_ylabel(f'Cadence {cad}')
        if j==0:
            ax.set_title(['Restored charge','Expected for the star','Residual / scatter'][i],fontsize=11)
        if i==2:
            ax.add_patch(Rectangle((1.5,2.5),1,1,ec='#111111',lw=1.6,fill=False))
fig.colorbar(ScalarMappable(Normalize(-2,31),cmap='viridis'),ax=axs[:,:2],
             label='Electrons/s',shrink=.83,location='bottom',aspect=36,pad=.03)
fig.colorbar(ScalarMappable(Normalize(-7,7),cmap='RdBu_r'),ax=axs[:,2],
             label='Local scales',shrink=.87,location='bottom',aspect=18,pad=.03)
fig.savefig(ROOT/'pair.png',dpi=180)
