"""Two independent measurements of one specular reflection forecast."""
from photometry import ROOT,GRID,P,HALF,rays,FIELDS,np,pd
from geometry import K
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
INK='#18334c'
BLUE='#116b83'
GOLD='#b2561e'
TEAL='#08795f'

def draw():
    f=pd.read_csv(ROOT/'prediction.csv').phase.iloc[0]
    a=pd.read_csv(ROOT/'early_sectors.csv')
    b=pd.read_csv(ROOT/'late_sectors.csv')
    d=pd.concat([a,b])
    d=d[(d.j==241)&d.PDCSAP_FLUX.notna()]
    e=pd.concat([pd.read_csv(ROOT/(g+'_scores.csv')) for g in ['HARPS1','HARPS2','ESPRESSO']])
    e=e[(e.band=='all')&(e.power==0)].sort_values('rv')
    fig,axes=plt.subplots(2,2,figsize=(11.8,7.85))
    x=np.linspace(-2.2,2.2,400)
    phi=f+x/(24*P)
    w,v,_=rays(f,phi)
    q=axes[0,0]
    q.fill_between(x,w,color='#d9edf1')
    q.plot(x,w,color=BLUE,lw=2)
    q.set(xlabel='Hours from predicted centre',ylabel='Relative brightness',xlim=(-2.2,2.2),ylim=(-.02,1.15))
    r=axes[0,1]
    v0=K*np.sin(2*np.pi*phi)
    r.plot(x,v0,color=GOLD,ls='--',label='Planet centre')
    r.plot(x[w>0],v[w>0],color=BLUE,lw=2.2,label='Specular ray')
    r.set(xlabel='Hours from predicted centre',ylabel='Radial velocity (km/s)',xlim=(-2.2,2.2))
    r.legend(loc='upper left',fontsize=8,frameon=False)
    s=axes[1,0]
    s.axhline(0,color='#9aacbb',lw=1)
    for i,series,color,label in [(0,d.iloc[:12],GOLD,'Selected'),(12,d.iloc[12:],BLUE,'Reserved')]:
        xx=np.arange(i,i+len(series))
        s.scatter(xx,series.PDCSAP_FLUX,s=23,color=color)
        s.hlines(series.PDCSAP_FLUX.median(),xx.min()-.35,xx.max()+.35,lw=2,color=color,label=label)
    s.set(xticks=np.arange(len(d)),xticklabels=d.sector.astype(int),xlabel='TESS sector with at least two events',ylabel='Fitted peak (ppm)')
    s.tick_params(axis='x',labelsize=7.6)
    s.legend(loc='upper left',ncols=2,frameon=False,fontsize=8)
    s.set_ylim(-22,59)
    u=axes[1,1]
    u.axhline(0,color='#9aacbb',lw=1)
    for name,color,marker,label in [('HARPS',BLUE,'o','HARPS'),('ESPRESSO',TEAL,'D','ESPRESSO')]:
        t=e[e.group.str.startswith(name)]
        u.scatter(t.rv,t.z,s=40,color=color,marker=marker,label=label,zorder=3)
    u.set(xlabel='Predicted velocity relative to the star (km/s)',ylabel='Spectral response (scaled)',ylim=(-3,2.45),xlim=(-106,-74))
    u.legend(loc='upper left',ncols=2,frameon=False,fontsize=8)
    for ax,title in zip(axes.flat,['A 3.78-hour sweep across the star','Motion of the reflected absorption lines',
                                  'The median faded from 10.61 to 0.88 ppm','Three of eight spectra had a positive response']):
        ax.spines[['right','top']].set_visible(False)
        ax.tick_params(colors=INK)
        ax.set_title(title,fontsize=11.2,loc='left',pad=10,color=INK,weight='bold')
        ax.grid(axis='y',color='#e5ebef',linewidth=.65)
        ax.set_axisbelow(True)
    fig.subplots_adjust(left=.085,right=.977,top=.828,bottom=.1,hspace=.53,wspace=.27)
    fig.text(.028,.934,'π Mensae c    /    Two tests of a predicted glint',fontsize=17,color=INK,weight='bold')
    fig.text(.029,.89,'A plane fixed in the rotating orbital frame would show different parts of the star as the reflection swept past Earth.',fontsize=10.4,color=INK)
    fig.savefig(ROOT/'glint.png',dpi=180)

if __name__=='__main__':draw()
