"""Show the moving-frame response before and after the wavelength was fixed."""
from sample_repeat import *
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

def render():
    profiles=pd.read_csv(ROOT/'profile.csv')
    norms=[]
    x=profiles.delta_km_s.to_numpy()
    r=profiles['index'].to_numpy()
    for part in ('early','late'):
        with np.load(DOP/'scratch'/('GJ_1214_b_'+part+'.npz')) as f:
            norms.append(f['score'][r])
    norms.append(profiles.planet.to_numpy())
    values=pd.DataFrame(dict(offset_km_s=x,selection=norms[0],confirmation=norms[1],additional=norms[2]))
    values.to_csv(ROOT/'comparison.csv',index=False,float_format='%.11g',lineterminator='\n')
    ink='#122e47';teal='#007368'
    plt.rcParams.update({'text.color':ink,'font.size':10,'axes.labelcolor':ink,
        'xtick.color':ink,'ytick.color':ink,'axes.edgecolor':'#c6cfd6',
        'axes.spines.top':False,'axes.spines.right':False})
    fig,ax=plt.subplots(3,1,figsize=(10,6.35),sharex=True)
    fig.subplots_adjust(left=.10,right=.95,top=.79,bottom=.18,hspace=.22)
    fig.text(.035,.919,'GJ 1214 b   /   One wavelength, three tests',size=18,weight='bold')
    fig.text(.035,.86,'The vertical line marks the prediction at 6764.762 Å in the moving frame. Only the first set selected this wavelength.',size=10.4)
    for k,(a,y,label) in enumerate(zip(ax,norms,['Selection   ·   33 nights','First check   ·   33 nights','Lower signal-to-noise   ·   73 other nights'])):
        a.axhline(0,color='#adbcc8',lw=1)
        a.axvline(0,color='#c75422',lw=1.5,ls='--')
        a.plot(x,y,color=ink if k==0 else teal,lw=1.7)
        z=y[x==0][0]
        a.scatter([0],[z],color='#c75422',s=42,zorder=3,edgecolor='white',linewidth=1)
        a.text(.01,.84,label,weight='bold',transform=a.transAxes,bbox=dict(facecolor='white',ec='none',alpha=.9,pad=1))
        a.text(.99,.84,f'At prediction   {z:+.2f}',ha='right',transform=a.transAxes,bbox=dict(facecolor='white',ec='none',alpha=.9,pad=1))
        a.set_xlim(-70,70)
        a.set_ylim(-4.5,5.3)
        a.set_yticks([-2,0,2,4])
    ax[1].set_ylabel('Combined response')
    ax[-1].set_xlabel('Offset from predicted line (km/s)')
    fig.text(.035,.034,'All three sets use different nights. The extra observations have lower catalog signal-to-noise and overlap the same calendar years.',size=9.6)
    fig.savefig(ROOT/'repeat.png',dpi=180,facecolor='white')
    plt.close(fig)
if __name__=='__main__':render()
