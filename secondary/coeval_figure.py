"""Show the shared WISE visit and paired comparison on identical exposures."""
from pathlib import Path
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent
INK,BLUE,AMBER = '#182d42','#2164a0','#b35425'
plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False,
                     'axes.labelcolor':INK,'text.color':INK,'axes.titlecolor':INK})


def run():
    controls = pd.read_csv(ROOT/'coeval_controls.csv')
    target = pd.read_csv(ROOT/'coeval_target.csv')
    masks = pd.read_csv(ROOT/'coeval_apertures.csv',dtype={'Source':str})
    masks = masks[(masks.Source=='6790307118467895040')&(masks.band==2)]
    bad = masks.loc[masks.nearest_mask<2,'scan_id']
    fig = plt.figure(figsize=(11.6,5.5))
    grid = fig.add_gridspec(2,2,left=.082,right=.945,bottom=.2,top=.75,wspace=.61,hspace=.22,
                            width_ratios=[1,1.15])
    w2 = fig.add_subplot(grid[0,0])
    w3 = fig.add_subplot(grid[1,0],sharex=w2)
    right = fig.add_subplot(grid[:,1])
    for band,ax in [(2,w2),(3,w3)]:
        for label in ['catalogue','image_over_A']:
            q = target[(target.method==label)&target.field_corrected].sort_values('mjd')
            t = (q.mjd-q.mjd.min())*24
            flux = 100*(q['rel'+str(band)]-1)
            keep = ~q.scan.isin(bad)
            c = BLUE if label=='catalogue' else AMBER
            ax.plot(t,flux,color=c,lw=1.2,alpha=.89)
            for ok,face in [(keep,c),(~keep,'white')]:
                ax.scatter(t[ok],flux[ok],s=26,facecolor=face,edgecolor=c,lw=1.3,zorder=3)
        ax.axhline(0,color='#98a6b0',lw=.8,zorder=-2)
        ax.set_ylabel(f'W{band} change (%)')
    w2.tick_params(labelbottom=False)
    w2.set_ylim(-7.3,5.8)
    w2.set_yticks([-5,0,5])
    w3.set_ylim(-38,40)
    w3.set_yticks([-30,-15,0,15,30])
    w2.set_title('Ten field-corrected measurements',loc='left',pad=10,fontweight='bold',fontsize=11)
    w3.set_xlabel('Hours after the first exposure')
    labels = ['Catalogue','Catalogue / A','Two-source fit','Single-source fit','Mixed fit']
    methods = ['catalogue','catalogue_over_A','image_over_A','single_over_A','mixed']
    ticks = np.arange(len(methods))[::-1]
    for label,y in zip(methods,ticks):
        for dy,cal,c in [(.15,False,'#8e9ba8'),(-.15,True,BLUE)]:
            p = controls[(controls.method==label)&(controls.field_corrected==cal)]
            change = p.r-p.paired_B
            right.scatter(change,y+dy+np.linspace(-.082,.082,len(p)),s=15,color=c,alpha=.74)
            right.text(1.025,y+dy,f'{(change>=0).sum()}/{len(p)}',
                       transform=right.get_yaxis_transform(),ha='left',va='center',color=c,fontsize=9)
    right.set_yticks(ticks,labels)
    right.axvline(0,color=INK,lw=1.)
    right.set_xlabel('Correlation of field star minus that of B')
    right.set_title('Controls on the same exposures',loc='left',pad=10,fontweight='bold',fontsize=11)
    for a in [w2,w3,right]:
        a.set_axisbelow(True)
        a.grid(color='#e4eaee',lw=.6)
    fig.text(.04,.927,'HD 202410 B   /   WISE in May 2010',fontweight='bold',fontsize=16)
    fig.text(.082,.843,'Catalogue',color=BLUE,fontweight='bold')
    fig.text(.173,.843,'Two-source fit',color=AMBER,fontweight='bold')
    fig.text(.555,.843,'Raw',color='#788796',fontweight='bold')
    fig.text(.61,.843,'Field corrected',color=BLUE,fontweight='bold')
    fig.text(.04,.055,'Open circles mark a missing W2 pixel within two pixels of B. Counts give the number of stars matching or exceeding its correlation.',
             fontsize=9.)
    fig.savefig(ROOT/'coeval.png',dpi=165,bbox_inches='tight',facecolor='white')
    plt.close(fig)


if __name__ == '__main__':
    run()
