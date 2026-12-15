"""Show comparable measured contrasts for every discovery and validation pair."""
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap

ROOT=Path(__file__).resolve().parent

def matrix(split):
    d=pd.read_csv(ROOT/f'{split}_scans.csv')
    g=d.pivot(index='choice',columns='key',values='score').sort_index(axis=1)
    x=g.to_numpy()
    a=(x[:,::2]-x[:,1::2])/np.sqrt(2.)
    s=pd.read_csv(ROOT/f'{split}_scores.csv')
    assert np.array_equal((a>0).sum(axis=1),s.positive_pairs)
    assert np.allclose(a.sum(axis=1)/np.sqrt(a.shape[1]),s.contrast)
    return a

def draw():
    x,y=matrix('fit'),matrix('third')
    pred=pd.read_csv(ROOT/'predictions.csv')
    ink='#112e43'
    plt.rcParams.update({'text.color':ink,'font.size':10,'axes.labelcolor':ink,
        'xtick.color':ink,'ytick.color':ink,'axes.edgecolor':'white'})
    fig,ax=plt.subplots(1,2,figsize=(11.8,4.35),gridspec_kw={'width_ratios':[16,8],'wspace':.09})
    fig.subplots_adjust(left=.16,right=.962,bottom=.33,top=.69)
    fig.text(.028,.90,'HD 219134 b   /   Five radio predictions',size=18,weight='bold')
    fig.text(.028,.822,'The first two observation pairs on each date selected the lines. The third pair tested them without any further adjustment.',size=11)
    cmap=LinearSegmentedColormap.from_list('rel',['#b34b1b','#eb9c63','#f5f5f1','#60b6ac','#03635e'])
    for k,(a,f) in enumerate(zip(ax,[x,y])):
        image=a.imshow(f,cmap=cmap,vmin=-3,vmax=3,aspect='auto',interpolation='nearest')
        a.set_xticks(np.arange(8)*(2-k)+(.5 if k==0 else 0.),np.arange(1,9))
        a.set_yticks(range(5),[f'{fr/1e6:.5f} MHz' for fr in pred.frequency_hz] if k==0 else [])
        a.tick_params(axis='both',length=0,pad=6)
        for j in np.arange(1,f.shape[1]):
            a.axvline(j-.5,color='white',lw=1.6 if k==1 or j%2==0 else .55)
        for j in range(1,5):a.axhline(j-.5,color='white',lw=1.6)
        for i,j in zip(*np.where(np.isfinite(f))):
            a.text(j,i,'+' if f[i,j]>0 else '−',ha='center',va='center',size=11,
                color='white' if abs(f[i,j])>1.8 else ink)
        a.set_title(['Selection    ·    16 pairs','Held out    ·    8 pairs'][k],loc='left',size=12,fontweight='bold',pad=10)
        a.set_xlabel('Observation date, in order',labelpad=5)
    cax=fig.add_axes([.16,.116,.45,.031])
    c=fig.colorbar(image,cax=cax,orientation='horizontal',ticks=[-3,-2,-1,0,1,2,3])
    c.ax.tick_params(length=0,pad=3,labelsize=9)
    fig.text(.16,.024,'Contrast per pair, in local noise units',size=9)
    fig.text(.65,.12,'+   Stronger toward the star',size=10,color='#03635e',weight='bold')
    fig.text(.65,.061,'−   Stronger in the comparison scan',size=10,color='#a34614',weight='bold')
    fig.savefig(ROOT/'pairs.png',dpi=180,facecolor='white')
    plt.close(fig)
if __name__=='__main__':draw()
