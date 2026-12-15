"""Show the moving target, predictions at its old position and the later orbital check."""
from phase_check import *
from spatial import augment,prediction
from phase_check import design,residualizer
import matplotlib.pyplot as plt
def main():
    d=prepare(pd.read_csv(ROOT/'fits.csv'))
    z=augment(d)
    m=pd.read_csv(ROOT/'spatial.csv')
    g=z[z.det==6]
    v=m[(m.reduction=='fits')&(m.detector==6)&(m.season==-1)].iloc[0]
    navy='#142b40';grey='#526777';teal='#007c79';gold='#bd5522';blue='#3761ae'
    plt.rcParams.update({'text.color':navy,'axes.labelcolor':grey,'axes.titlecolor':navy,'ytick.color':grey,
        'xtick.color':grey,'font.size':10.2,'axes.spines.top':False,'axes.spines.right':False,
        'axes.edgecolor':'#b9c9d1','axes.titlepad':13})
    fig=plt.figure(figsize=(13.2,8.35),facecolor='white')
    fig.text(.055,.939,'LHS 1817 moved. Did it leave an infrared source behind?',fontsize=19,weight='bold')
    fig.text(.055,.897,'SPHEREx spectral images   /   2025–26   /   D5 and D6   /   Each dot is an accepted exposure',color=grey,fontsize=11.4)
    a=fig.add_axes([.09,.535,.247,.26])
    a.set_title('A    Motion on the sky',loc='left',fontsize=12,weight='bold')
    origin=pos(2010.5,False)
    show=lambda r:(r-origin)*[np.cos(np.deg2rad(origin[1])),1.]*3600.
    final=show(pos(2026.5,False))
    a.annotate('',xy=final,xytext=(0.,0.),arrowprops=dict(arrowstyle='->',lw=1.6,color=grey))
    a.scatter([0],[0],facecolors='none',s=110,edgecolors=gold,lw=2,zorder=3)
    a.text(-1.6,-.6,'2010.5',ha='left',color=gold)
    a.scatter(*final,marker='*',s=240,c=teal,zorder=3)
    a.text(final[0]-1.7,final[1]-.5,'2026.5',ha='left',color=teal)
    a.text(8.7,-6.8,f'{np.linalg.norm(final):.1f}″',weight='bold')
    a.set(xlim=(11,-10),ylim=(-16.5,3.8),xlabel='East (arcsec)',ylabel='North (arcsec)')
    a.set_aspect('equal');a.grid(alpha=.2)
    b=fig.add_axes([.457,.535,.484,.26])
    b.set_title('B    Flux at the old sky position',loc='left',fontsize=12,weight='bold')
    b.axhline(0,color=grey,lw=.6)
    for det,col in [(5,blue),(6,teal)]:
        q=z[z.det==det]
        b.scatter(q.wave,q.diff_mJy,c=col,s=15,alpha=.60,label=f'D{det} residual')
    t=np.linspace(z.wave.min(),z.wave.max(),300)
    for temp,ls in [(582,'-'),(400,'--')]:
        b.plot(t,prediction(t,temp),color=gold,ls=ls,lw=2,label=f'{temp} K fixed source')
    b.legend(fontsize=9.4,ncol=2,frameon=False,loc='upper left')
    b.set(xlabel='Wavelength (μm)',ylabel='Flux density (mJy)')
    b.set_ylim(-1.65,5.4)
    b.text(.99,.035,f'D6 median  {v.old_minus_ring:+.2f} mJy',transform=b.transAxes,ha='right',va='bottom',weight='bold',color=teal)
    b.grid(axis='y',alpha=.15)
    c=fig.add_axes([.102,.132,.839,.266])
    c.set_title('C    Does the 2010 modulation repeat near 4.7 μm?',loc='left',fontsize=12,weight='bold')
    y=np.log(g.star_mJy.to_numpy())
    X=design(g,'channel')
    f=np.cos(2*np.pi*(g.phase.to_numpy()-PEAK))
    model=fit(g,y,'channel')
    beta=model['coefficient']
    residual=y-X@np.linalg.pinv(X)@(y-beta*f)
    for j,l in enumerate(['Sep 2025','Mar 2026','Sep 2026']):
        ok=g.season==j
        c.scatter(g.phase[ok],100*np.expm1(residual[ok]),s=24,c=[teal,blue,'#88518f'][j],alpha=.85,label=l)
    x=np.linspace(0,1,300);shape=np.cos(2*np.pi*(x-PEAK))
    c.plot(x,5.7*shape,color=gold,lw=1.8,ls='--',label='2010 scale (5.7%)')
    c.plot(x,100*np.expm1(beta*shape),color=navy,lw=2,label=f'D6 fit ({100*beta:+.2f}%)')
    c.set(xlim=(0,1),xlabel='Orbital phase at the published 7.44-hour period',ylabel='Flux change (%)')
    c.set_ylim(-7.3,9.3);c.set_yticks([-6,-3,0,3,6])
    c.grid(alpha=.15)
    c.legend(fontsize=9.5,frameon=False,loc='upper center',ncol=5)
    fig.text(.055,.024,'A uses linear motion. B subtracts the median of 15 rotated positions. C removes channel and season offsets. SPHEREx does not reach the 12 or 22 μm bands.',color=grey,fontsize=9.5)
    fig.savefig(ROOT/'motion.png',dpi=155,facecolor='white');plt.close(fig)
if __name__=='__main__':main()
