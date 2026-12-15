"""Two localizations on actual TESS difference pixels and the reserved comparison."""
from centres import ROOT,rows,exposure,WCS,field,np,pd,X,Y
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

ink='#152f47'
teal='#087d74'
rust='#c64c23'
plt.rcParams.update({'text.color':ink,'axes.labelcolor':ink,'xtick.color':ink,'ytick.color':ink,
                     'font.family':'DejaVu Sans','font.size':10,'axes.spines.top':False,
                     'axes.spines.right':False,'axes.edgecolor':'#91a7b5'})
def example(ax,r):
    sid=int(r.source_id)
    row,=rows('predictions.csv',sid)
    d=exposure(sid,row)
    w=WCS(str(d['wcs'][6]))
    f=field(sid,row,d,w)
    flux=d['flux'].astype(float)
    flux-=np.median(flux[:,np.hypot(X-10,Y-10)>5],axis=1)[:,None,None]
    diff=flux[6]-np.median(flux[np.arange(13)!=6],axis=0)
    ax.imshow(diff,cmap='magma',origin='lower',vmin=-1.5,vmax=max(1.,diff[9:12,9:12].max()),
              interpolation='nearest')
    for i,colour,marker in [(1,'#73defe','s'),(0,'white','o')]:
        pt=f.iloc[i]
        ax.plot(pt.x,pt.y,marker=marker,ms=12,mfc='none',mec=colour,mew=1.5)
    ax.set(xlim=(6.5,13.5),ylim=(6.5,13.5),xticks=[],yticks=[])
    ax.set_title(f'TESS frame {r.ffi}',loc='left',size=12,fontweight=650,pad=9)
    ax.set_xlabel(f'{r.separation:.2f}″ from target\n{r.source_to_neighbour:.2f}″ from neighbour',labelpad=9)
    ax.plot([7,8],[7,7],lw=2,color='white')
    ax.text(8.22,7,'21″',color='white',va='center',fontsize=9)

def compare(ax):
    d=pd.read_csv(ROOT/'differences.csv')
    h=d[d.held&(d.reason=='ok')]
    a=h[h['shift']==0].set_index(['source_id','event'])
    b=h[h['shift']!=0].set_index(['source_id','event'])
    t=a.join(b,how='inner',rsuffix='_ctl')
    assert len(t)
    for i,row in enumerate(t.sort_values('low').itertuples()):
        col=teal if row.low>=5 else '#9cabb6'
        ax.plot([i,i],[row.low_ctl,row.low],lw=.95,color=col,alpha=.64,zorder=1)
    t=t.sort_values('low')
    x=np.arange(len(t))
    ax.scatter(x,t.low,s=17,c=np.where(t.low>=5,teal,'#8295a4'),lw=0,zorder=3)
    ax.scatter(x,t.low_ctl,s=17,marker='x',color=rust,lw=1,zorder=2)
    ax.axhline(5,ls='--',color=ink,lw=.85)
    ax.set(xticks=[],xlabel=f'{len(t)} pairs, sorted by flare score',ylabel='Excess in local noise units')
    ax.set_title('Reserved TESS exposures',loc='left',fontweight=650,size=12,pad=9)
    ax.legend(handles=[Line2D([],[],marker='o',ms=5,color=teal,lw=0,label='Gaia time'),
                    Line2D([],[],marker='x',ms=5,color=rust,lw=0,label='One day away')],
                    loc='upper left',frameon=False,fontsize=9,handletextpad=.1)

def run():
    fig=plt.figure(figsize=(11.5,4.85))
    spec=fig.add_gridspec(1,3,width_ratios=[1,1,1.5],left=.045,right=.975,bottom=.245,top=.80,wspace=.31)
    for i,r in enumerate(pd.read_csv(ROOT/'centres.csv').itertuples()):
        example(fig.add_subplot(spec[0,i]),r)
    compare(fig.add_subplot(spec[0,2]))
    fig.text(.045,.918,'Did the flash reach both spacecraft?',size=18,fontweight=700)
    fig.text(.045,.050,'Two events on 17 August 2018. Each image has its own intensity scale. A circle marks the target and a square its nearest Gaia neighbour.',fontsize=9)
    fig.savefig(ROOT/'flashes.png',dpi=165,facecolor='white')
    plt.close(fig)
if __name__=='__main__': run()
