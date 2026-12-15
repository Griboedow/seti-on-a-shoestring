"""Compare individual measurements, stellar variation and the thermal forecasts."""
from pathlib import Path
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent
BLUE, RUST, GREEN, INK = '#2164a0', '#b35425', '#087967', '#182d42'
plt.rcParams.update({'font.size': 10, 'axes.spines.top': False, 'axes.spines.right': False,
                     'axes.labelcolor': INK, 'text.color': INK, 'axes.titlecolor': INK})


def read(name):
    p = ROOT/(name+'.csv')
    if p.stat().st_size<=3:
        return pd.DataFrame(columns=['release','version','det','ratio','wave'])
    return pd.read_csv(p,dtype={'id':str})


def run():
    signed, free = read('forced_spectra'),read('spectra')
    anchors = read('anchors').query("band=='GJH'").assign(version='primary')
    results = [read('summary'), read('forced_summary'), anchors]
    loo = [read('loo'), read('forced_loo'), read('anchor_controls').query("band=='GJH'")]
    tested = read('forced_tested')
    fig,ax = plt.subplots(2,2,figsize=(11.5,7.6),gridspec_kw={'height_ratios':[1.,1.15]})
    for j,(release,name) in enumerate([('dr1','DR1'),('qr3','QR3')]):
        upper, lower = ax[:,j]
        sub = signed[signed.release==release]
        regular = free[free.release==release]
        upper.axhline(0,color='#87929e',lw=.8)
        upper.axvspan(4.35,4.45,color='#e8ecef',alpha=.6)
        for det in [5,6]:
            t = sub[sub.det==det].sort_values('wave')
            photo = t.photosphere.to_numpy()
            from spx_score import model
            for temp,color,line in [(600,GREEN,'--'),(1000,RUST,'-')]:
                flux = model(temp,t.wave.to_numpy(),photo)
                upper.plot(t.wave,100*(flux/photo-1),ls=line,color=color,lw=1.6,
                           label=f'{temp} K model' if det==5 else None)
        upper.scatter(sub.wave,100*(sub.ratio-1),s=18,marker='o',label='Forced at Gaia position',
                      color=BLUE,alpha=.72)
        upper.scatter(regular.wave,100*(regular.ratio-1),s=22,marker='o',label='Free centroid',
                      edgecolor=INK,facecolor='none',linewidth=.85)
        upper.set_xlabel('Wavelength (μm)')
        upper.set_title(name,loc='left',fontweight='bold',pad=8,fontsize=12)
        upper.set_xlim(3.86,5.02)
        upper.set_xticks(np.arange(3.9,5.01,.2))
        y = 0.
        ticks = []
        labels = []
        for det in [6,5]:
            for method,(table,ref,tag,col) in enumerate(zip(results,loo,['Free','Forced','G/J/H'],[INK,BLUE,'#92518d'])):
                q = table[(table.det==det)&(table.release==release)&(table.version=='primary')].iloc[0]
                ctrl = ref[ref.det==det]
                yy = y-.62*method
                ticks.append(yy)
                labels.append(f'D{det} {tag}  ({q.n})')
                jitter = np.linspace(-.14,.14,len(ctrl))
                lower.scatter(100*(ctrl.ratio-1.), yy+jitter, color='#99a6b0',s=13,alpha=.72,
                              label='Control stars' if y==0 and method==0 else None)
                if np.isfinite(q.ratio):
                    lower.scatter(100*(q.ratio-1.),yy,color=col,s=54,marker='D',edgecolor='white',
                                  linewidth=.7,zorder=4,label='HD 202410 B' if y==0 and method==0 else None)
                else:
                    lower.text(.96,yy,'Too few images',ha='right',va='center',transform=lower.get_yaxis_transform(),
                               fontsize=8,color='#6f7982')
                if method==2:
                    continue
                check = tested[(tested.det==det)&(tested.release==release)]
                for temp,color in [(600,GREEN),(1000,RUST)]:
                    u=check[check.temp==temp]
                    if len(u):
                        lower.plot([100*(u.ratio.item()-1)]*2,[yy-.21,yy+.21],color=color,lw=2.)
            y -= 2.2
        lower.set_yticks(ticks,labels)
        lower.set_ylim(min(ticks)-.42,.45)
        lower.set_xlabel('Median difference from stellar spectrum (%)')
        lower.axvline(0,color='#87929e',lw=.8,zorder=-2)
        for a in ax[:,j]:
            a.grid(color='#e2e8ec',zorder=-3,alpha=.85,lw=.6)
            a.set_axisbelow(True)
    ax[0,0].set_ylabel('Difference from stellar spectrum (%)')
    lo,hi = np.array([a.get_ylim() for a in ax[0]]).T
    for a in ax[0]:
        a.set_ylim(min(-4.,lo.min()),hi.max()+.5)
    xlow,xhigh = np.array([a.get_xlim() for a in ax[1]]).T
    for a in ax[1]:
        a.set_xlim(xlow.min(),xhigh.max())
    fig.subplots_adjust(left=.125,right=.977,top=.81,bottom=.15,wspace=.34,hspace=.45)
    fig.text(.055,.939,'HD 202410 B compared with 20 M stars',fontweight='bold',fontsize=16)
    handles, labels = ax[0,0].get_legend_handles_labels()
    h,l = ax[1,0].get_legend_handles_labels()
    fig.legend(handles+h,labels+l,ncol=6,loc='upper left',bbox_to_anchor=(.045,.918),
               fontsize=9.6,frameon=False,columnspacing=1.25,handletextpad=.45)
    fig.text(.055,.047,'Vertical marks show W3 predictions using Ks. Purple diamonds use the same free centroids and a G/J/H estimate of the stellar flux.',
             fontsize=9.1,color=INK)
    fig.savefig(ROOT/'spectra.png',dpi=165,bbox_inches='tight',facecolor='white')
    plt.close(fig)


if __name__ == '__main__':
    run()
