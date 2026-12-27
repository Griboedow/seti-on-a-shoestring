"""Positions and the two independent minima in Palomar r-band measurements."""
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np
from locate import ROOT, pd, SITES, sample, phase_model

ink='#152f47'
teal='#087d74'
orange='#bd481c'
muted='#526c82'
plt.rcParams.update({'text.color':ink,'axes.labelcolor':ink,'xtick.color':muted,
                     'ytick.color':muted,'axes.spines.top':False,'axes.spines.right':False,
                     'axes.edgecolor':'#b8c5cd','font.size':10})
fig,axs=plt.subplots(1,3,figsize=(12,4.7),width_ratios=[.8,1,1])
fig.subplots_adjust(left=.06,right=.978,bottom=.18,top=.75,wspace=.31)
fig.text(.032,.907,'Two eclipses, both at the neighboring star',fontsize=18,weight='bold')
ax=axs[0]
ra,dec=SITES['central']
gx,gy=SITES['neighbor']
x,y=(gx-ra)*3600*np.cos(np.deg2rad(dec)),(gy-dec)*3600
ax.plot([0,x],[0,y],ls='--',c=muted)
ax.scatter(0,0,s=100,color=orange,zorder=3)
ax.scatter(x,y,s=100,marker='D',color=teal,zorder=3)
ax.text(-.4,6,'12.1″',color=muted,fontsize=11)
ax.text(0,-1.7,'TOIs 3985 and 3987',ha='center',va='top',c=orange,weight='bold',fontsize=9)
ax.text(x,y+1.6,'TIC 452972463',ha='center',c=teal,weight='bold',fontsize=9)
ax.set(xlim=(11,-8),ylim=(-5,16),xlabel='East offset (arcsec)',ylabel='North offset (arcsec)')
ax.set_aspect('equal')
ax.set_title('Sky positions',fontsize=11,loc='left',pad=10,weight='bold')
d=pd.read_csv(ROOT/'ztf.csv.gz')
p,phase,sec=sample(d,'zr')
f=phase_model()[1]
for j,ax in enumerate(axs[1:]):
    delta=(phase-j*sec+.5)%1-.5
    use=np.abs(delta)<.036
    ax.axvspan(-.012*24/f,.012*24/f,color='#e7eff3')
    ax.axhline(0,c='#91a5b2',lw=.8,ls='--')
    for z,col,marker in [('c',orange,'o'),('m',teal,'D')]:
        v=p['residual_'+z].values
        ax.scatter(delta[use]*24/f,v[use],s=22,alpha=.52,c=col,marker=marker,edgecolor='none')
        inwin=abs(delta)<=.012
        level=pd.Series(v[inwin]).groupby(np.floor(p.mjd_m.values[inwin])).mean().mean()
        ax.hlines(level,-.012*24/f,.012*24/f,color=col,lw=2.5)
    ax.set(xlim=(-5.6,5.6),ylim=(.19,-.145),xlabel='Hours from predicted minimum')
    ax.set_title(['Primary eclipse','Secondary eclipse'][j],loc='left',fontsize=11,pad=10,weight='bold')
    if not j:
        ax.set_ylabel('Dimming in ZTF r (mag)')
    else:
        ax.tick_params(labelleft=False)
fig.legend([Line2D([],[],marker=k,color=c,ls='none') for k,c in [('D',teal),('o',orange)]],
           ['Neighbor','Central aperture'],frameon=False,ncol=2,loc='upper right',
           bbox_to_anchor=(.97,.958),fontsize=10)
fig.savefig(ROOT/'location.png',dpi=151)
