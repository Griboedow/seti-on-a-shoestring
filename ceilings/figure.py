"""Observed shapes of three early catalogue peaks and the strongest later sample."""
from search import ROOT,pd,np,load
from history import TIC,CACHE,FILES,fits,line
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

def run():
    x = pd.read_csv(ROOT/'history.csv')
    q = x[x.selected].sort_values('peak_time')
    level = pd.read_csv(ROOT/'levels.csv').level.iat[0]
    navy,blue,orange = '#122e49','#047776','#b24b24'
    plt.rcParams.update({'text.color':navy,'xtick.color':navy,'ytick.color':navy,
                         'axes.labelcolor':navy,'axes.edgecolor':'#cbd7dc','font.size':10})
    fig,ax = plt.subplots(1,4,figsize=(11.2,4.35),sharey=True)
    fig.subplots_adjust(left=.077,right=.975,bottom=.22,top=.69,wspace=.16)
    fig.text(.044,.875,'Three similar heights, three short peaks',weight='bold',size=19)
    fig.text(.044,.793,'TIC 401422330    /    TESS two-minute photometry    /    Shading marks ±15% of the predicted rise',size=11)
    for a,r in zip(ax[:3],q.itertuples()):
        with fits.open(CACHE/FILES[r.sector][0],memmap=False) as hd:
            d = hd[1].data
            t = (d['TIME']-r.peak_time)*1440.
            y = d['PDCSAP_FLUX'].astype(float)
            ok = (d['QUALITY']==0)&np.isfinite(t+y+d['SAP_FLUX'])
            sel = ok&(((t>=-120)&(t<=-12))|((t>=60)&(t<=120)))
            rel = y/np.polyval(line(t[sel],y[sel]),t)-1
            keep = ok&(abs(t)<45)
            a.plot(t[keep],rel[keep]*100,'.-',lw=1.6,color=blue)
            a.set_title(r.date_tdb,color=blue,size=11,weight='bold')
    z = load(next(pd.read_csv(ROOT/'files.csv').itertuples()))
    med = pd.Series(z.f[:,0]).rolling(51,center=True,min_periods=26).median().to_numpy()
    f = z.f[:,0]/med-1
    i = np.nanargmax(f)
    t = 1440.*(z.t-z.t[i])
    use = abs(t)<45
    print('Strongest later sample',z.t[i],f[i],flush=True)
    ax[3].plot(t[use],f[use]*100,'.-',lw=1.6,color=orange)
    ax[3].set_title('Sector 70 maximum',color=orange,size=11,weight='bold')
    for a in ax:
        a.axhspan(85*level,115*level,color='#fbebd9',zorder=-2)
        a.axhline(100*level,color='#ac6437',lw=.8,ls='--')
        a.axhline(0,color='#9cabb8',lw=.7)
        a.spines[['right','top']].set_visible(False)
        a.set(xlim=(-17,41),xticks=[-15,0,15,30])
    ax[0].set_ylabel('Extra light (%)')
    fig.text(.53,.095,'Minutes from the selected sample',ha='center',size=11)
    fig.text(.044,.023,'Baselines use the two-sided fit in 2021 and a rolling median to locate the 2023 maximum.',size=9)
    fig.savefig(ROOT/'peaks.png',dpi=150)
if __name__ == '__main__':
    run()
