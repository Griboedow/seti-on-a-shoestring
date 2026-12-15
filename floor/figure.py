"""Compare later W2 brightness with the two early means and troughs."""
from retrieve import ROOT,np,pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from astropy.time import Time

def run():
    visits=pd.read_csv(ROOT/'visits.csv')
    summary=pd.read_csv(ROOT/'calibration.csv')
    placebos=pd.read_csv(ROOT/'placebos.csv')
    navy='#173550'
    teal='#007e77'
    rust='#bc5025'
    plt.rcParams.update({'text.color':navy,'xtick.color':navy,'ytick.color':navy,
                     'axes.labelcolor':navy,'axes.edgecolor':'#c3d1db','font.size':10})
    fig,ax=plt.subplots(2,2,figsize=(11.5,6.1),gridspec_kw={'width_ratios':[1.8,1.]})
    fig.subplots_adjust(left=.085,right=.97,top=.75,bottom=.18,hspace=.37,wspace=.22)
    fig.text(.046,.902,'LHS 1817 was fainter after the large orbital swings faded',size=18,weight='bold')
    fig.text(.046,.84,'Each row uses a separate 2010 reference. Both use the same 21 later visits at 4.6 µm.',size=11)
    for j,title in enumerate(['March 2010','September 2010']):
        a,b=ax[j]
        v=visits[visits.early==j]
        s=summary[(summary.early==j)&(summary.pool=='all')&(summary.part=='all')].iloc[0]
        t=Time(v.mjd.to_numpy(),format='mjd').decimalyear
        change=100*(v.corrected/s['mean']-1)
        low=-100*s.amplitude/s['mean']
        a.axhline(0,color=navy,lw=1)
        a.axhline(low,color=rust,lw=1.5,ls='--')
        a.plot(t,change,'o-',ms=4.5,color=teal,lw=1.1)
        a.text(2024.53,.3,'Early mean',ha='right',va='bottom',fontsize=9)
        a.text(2024.53,low-.28,'Early minimum',ha='right',va='top',color=rust,fontsize=9)
        a.set(xlim=(2013.65,2024.9),ylim=(-7.4,1.9),ylabel='Change (%)')
        a.set_title(title,loc='left',size=11,color=navy,weight='bold')
        r=-100*placebos[placebos.visit==j].loss
        b.hist(r,bins=np.arange(-6.,8.1,.35),color='#93b7c9')
        target=-100*s.loss/s['mean']
        b.axvline(target,color=teal,lw=2.2)
        b.text(target+.18,b.get_ylim()[1]*.70,f'{target:.2f}%',color=teal,size=11,weight='bold')
        b.set_title('250 comparison stars',size=11,color=navy,weight='bold',loc='left')
        b.set(ylabel='Stars',xlim=(-6.1,8.))
        for sub in (a,b):
            sub.spines[['top','right']].set_visible(False)
    ax[1,0].set_xlabel('Year of NEOWISE visit')
    ax[1,1].set_xlabel('Median change (%)')
    fig.text(.047,.031,'The dashed lines show loss of a source that reached zero at the early trough. The field comparison controls for calibration shifts.',size=9)
    fig.savefig(ROOT/'decline.png',dpi=150)
if __name__=='__main__': run()
