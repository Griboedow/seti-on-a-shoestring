"""Show which image-shape statistics would detect a transit confined to star B."""
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

HERE=Path(__file__).resolve().parent
navy,teal,amber,grey='#193652','#007973','#ba481b','#52738e'
plt.rcParams.update({'text.color':navy,'axes.labelcolor':navy,'font.size':10.5,'axes.titleweight':'bold',
                     'xtick.color':navy,'ytick.color':navy,'axes.edgecolor':'#c6d1de',
                     'axes.spines.top':False, 'axes.spines.right':False})
fig=plt.figure(figsize=(11,6.1),layout='constrained')
fig.suptitle('HD 139139    /    Would a dip on star B change the image shape?',fontsize=16,fontweight='bold')
gs=fig.add_gridspec(2,2,width_ratios=[1,1.8],hspace=.08,wspace=.10)
a=fig.add_subplot(gs[:,0])
pix=pd.read_csv(HERE/'pixels.csv')
data=pix.pivot(index='row',columns='column',values='median')
a.imshow(np.log10(data),extent=[542.5,554.5,224.5,236.5],origin='lower',cmap='magma')
a.axvspan(549.5,550.5,color='#cbd9e5',alpha=.9)
a.axvline(550.5,color=navy,lw=.8)
a.set(xlabel='Detector column',ylabel='Detector row')
a.set_xticks(np.arange(544,555,2))
a.set_title('K2   ·   column 550 hidden',fontsize=12,loc='left',pad=10)
a.text(550,234.7,'550',rotation=90,color=navy,ha='center',va='center',fontweight='bold')
a.text(544.2,225.6,'Outside dips',color='white',fontsize=9)
a.set_yticks([226,228,230,232,234,236])
for label,x,y,tx,ty in [('A',550.166,231.162,553.1,229),('B',549.539,231.710,546.6,233)]:
    a.scatter([x],[y],facecolors='none',s=75,lw=1.6,edgecolors=navy,zorder=4)
    a.annotate(label,(x,y),xytext=(tx,ty),color=navy,fontsize=12,fontweight='bold',
               ha='center',va='center',bbox=dict(boxstyle='circle,pad=.25',fc='white',ec='none'),
               arrowprops=dict(color='white',lw=1.4,arrowstyle='-',shrinkB=6))
for j,(file,title) in enumerate([('replays','Fixed weights   ·   48% recovery'),('moved_replays','Moving weights   ·   100% recovery')]):
    b=fig.add_subplot(gs[j,1])
    d=pd.read_csv(HERE/(file+'.csv'))
    null=d.observed[1:]
    plus=null+d.added_B[1:]
    bins=np.arange(-1.5,2.4,.07)
    for z,col,k in [(null,grey,'No addition'),(plus,teal,'B dimmed')]:
        b.hist(z,bins=bins,histtype='stepfilled',color=col,alpha=.72,label=k)
    b.axvline(d.observed[0],color=amber,lw=2.2,label='Measured')
    b.set(xlim=(-1.2,2.15),ylabel='Shifted trials')
    b.set_title(title,loc='left',fontweight='bold',fontsize=12)
    b.text(d.observed[0]+.05,b.get_ylim()[1]*.9,f'{d.observed[0]:+.3f}',color=amber,fontweight='bold')
    if not j:b.legend(loc='upper left',frameon=False,fontsize=9)
    else:b.set_xlabel('Shape score   ·   positive for missing light from B')
fig.savefig(HERE/'shape.png',dpi=180)
