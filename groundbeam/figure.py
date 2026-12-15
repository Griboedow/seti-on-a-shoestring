"""One two-site event and all measured brightness changes relative to the forecast."""
from predict import ROOT,pd,np,verify,hashlib
from space import CACHE
from astropy.io import fits
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

ink='#16344c'
space='#345b9a'
green='#00776a'
red='#c65529'
grid='#dbe4eb'
plt.rcParams.update({'text.color':ink,'axes.labelcolor':ink,'xtick.color':ink,'ytick.color':ink,
                     'font.family':'DejaVu Sans','font.size':10,'axes.spines.top':False,
                     'axes.spines.right':False,'axes.edgecolor':'#91a7b5'})
def example(ax,d):
    q=d[d.TIC==272781624].sort_values('btjd')
    assert set(q.index)=={43,51}
    t=pd.read_csv(ROOT/'tess.csv').set_index('node').loc[43]
    p=CACHE/t.file
    assert hashlib.sha256(p.read_bytes()).hexdigest()==t.sha256
    with fits.open(p,memmap=False) as hd:
        raw=hd[1].data
        minutes=(raw['TIME'].astype(float)-q.peak_time.iloc[0])*1440.
        use=(raw['QUALITY']==0)&(minutes>=-12)&(minutes<=26.)
        rate=raw['SAP_FLUX'][use].astype(float)/max(t.sap_before,t.sap_after)
        ax.plot(minutes[use],rate,'o-',lw=1.5,ms=4,color=space)
    x=q.dt.to_numpy()
    y=1+q.corrected.to_numpy()
    ax.errorbar(x,y,xerr=.25,yerr=q.sigma.to_numpy(),lw=1.7,color=green,fmt='o',ms=6,capsize=3)
    for j in range(len(x)):
        ax.annotate(f'{y[j]:.2f}×',(x[j],y[j]),xytext=(12,-3),textcoords='offset points',
                    fontsize=10,color=green,fontweight='bold')
    ax.axhline(1,ls='--',color=ink,lw=.8,zorder=-2)
    ax.set_yscale('log')
    ax.set(ylim=(.88,10),xlim=(-13,26),yticks=[1,1.5,2,3,5,8],yticklabels=['1','1.5','2','3','5','8'],
           xlabel='Minutes from the TESS peak',ylabel='Brightness relative to quiescence')
    ax.minorticks_off()
    ax.set_title('One flare on TIC 272781624',weight='bold',loc='left',size=12,pad=12)
    ax.legend(handles=[Line2D([],[],marker='o',color=green,lw=0,label='ZTF g, 30 s'),
                       Line2D([],[],marker='o',color=space,lw=1.4,label='TESS, 120 s')],
              loc='center right',frameon=False,fontsize=9)
def distribution(ax,d):
    for k,color,shape in [('zg',green,'o'),('zr',red,'^')]:
        h=d[d.filtercode==k]
        ax.errorbar(h.expected*100,h.corrected*100,yerr=h.sigma*100,fmt=shape,ms=5,color=color,
                    mfc=color,mew=.35,mec='white',label='ZTF '+k[-1],capsize=0,elinewidth=.9,alpha=.92)
    gridx=np.geomspace(.3,30,200)
    ax.plot(gridx,gridx,ls='--',color=ink,lw=1.1,label='Matches forecast',zorder=-2)
    ax.set_xscale('log')
    if np.min(d.corrected-d.sigma)>0:
        ax.set_yscale('log')
        ax.set(ylim=(.3,1000),yticks=[.5,1,3,10,30,100,300,1000],yticklabels=['0.5','1','3','10','30','100','300','1,000'])
    else:
        ax.set_yscale('asinh',linear_width=3)
        ax.set(yticks=[-10,0,10,30,100,300,1000],yticklabels=['−10','0','10','30','100','300','1,000'])
    ax.set(xlim=(.35,27),xticks=[.5,1,2,5,10,20],xticklabels=['0.5','1','2','5','10','20'],
           xlabel='Conservative forecast (%)',ylabel='Measured ground excess (%)')
    ax.minorticks_off()
    ax.set_title(f'All {len(d)} calibrated exposures',weight='bold',loc='left',size=12,pad=12)
    ax.legend(frameon=False,fontsize=9,loc='lower right')

def run():
    verify()
    p=pd.read_csv(ROOT/'predictions.csv').set_index('node')
    h=pd.read_csv(ROOT/'dr24.csv').set_index('node')
    d=p.join(h[h.status=='covered'].drop(columns=['status']),how='inner')
    fig,axes=plt.subplots(1,2,figsize=(11.2,5.25))
    fig.subplots_adjust(left=.085,right=.963,bottom=.225,top=.8,wspace=.31)
    for ax in axes:
        ax.grid(axis='y',color=grid,lw=.7)
        ax.set_axisbelow(True)
    example(axes[0],d)
    distribution(axes[1],d)
    fig.text(.036,.915,'Did the same flare reach Palomar?',size=18,fontweight='bold')
    fig.text(.036,.045,'The two cameras observe different colours. The forecast assumes smooth optical emission. Bars show measurement errors only.',size=9)
    fig.savefig(ROOT/'ground.png',dpi=165,facecolor='white')
    plt.close(fig)
if __name__=='__main__': run()
