"""Plot measured aperture flux, detector-level residuals and the spatial controls."""
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Patch,Rectangle
from matplotlib.lines import Line2D
import numpy as np,pandas as pd
ROOT=Path(__file__).resolve().parent
dark='#152c40'
blue='#1e648a'
rust='#b7472c'
muted='#546d7c'
teal='#087965'
shade='#d7efe5'
plt.rcParams.update({'font.size':10.5,'axes.spines.top':False,'axes.spines.right':False,
        'axes.edgecolor':'#c3d0d5','axes.labelcolor':dark,'text.color':dark,'xtick.color':muted,'ytick.color':muted})
h=pd.read_csv(ROOT/'neighbourhood.csv')
d=pd.read_csv(ROOT/'minute_samples.csv')
bounds=pd.read_csv(ROOT/'boundaries.csv').set_index('quarter')
fits=pd.read_csv(ROOT/'trend_checks.csv')
fig,axes=plt.subplots(2,2,figsize=(12,7.15),sharex=True)
fig.subplots_adjust(left=.085,right=.972,top=.794,bottom=.18,hspace=.28,wspace=.18)
fig.text(.032,.936,'Kepler-27  /  The light was already changing',fontsize=19,weight='bold')
fig.text(.032,.883,'Two predicted alignments of planets d and c, timed from a published orbital solution',fontsize=12,color=muted)
for col,title in enumerate(['Measured light near the star','Residual after fitting the image of the star']):
    axes[0,col].set_title(title,loc='left',pad=12,weight='bold',fontsize=12)
for i,(q,e) in enumerate([(10,3),(15,10)]):
    a,b=axes[i]
    r=bounds.loc[q]
    v=h[h.quarter==q]
    t=(v.bkjd-r.start)*24
    y=(v.flux/v[v.inside].flux.mean()-1)*1.e6
    m=d[d.quarter==q].copy()
    m['hours']=(m.bkjd-r.start)*24
    m['shifted']=m.ppm-m[m.predicted].ppm.mean()
    bins=m.groupby(np.floor(m.hours*3)).agg(t=('hours','mean'),val=('shifted','mean'),n=('shifted','count'))
    k=bins[bins.n>=10]
    end=(r.end-r.start)*24
    for ax in a,b:
        ax.axvspan(0,end,color=shade,lw=0)
        ax.axhline(0,color='#9aacb7',ls=':',lw=.9)
        ax.set(xlim=(-5.7,8.3),xticks=[-4,-2,0,2,4,6,8])
        ax.tick_params(length=3)
    a.scatter(k.t,k.val,s=20,color=blue,zorder=3)
    a.plot(t.where(v.good),y,lw=1,color=blue,alpha=.4,zorder=2)
    a.scatter(t[~v.good],y[~v.good],edgecolor=muted,facecolor='white',s=24)
    a.text(.03,.91,f'Q{q}   •   {r.duration_min:.0f} min',transform=a.transAxes,weight='bold',fontsize=10,color=dark)
    a.set_ylabel('Relative flux  /  ppm')
    lim=((-3500,4000) if not i else (-3000,3500))
    a.set_ylim(*lim)
    b.plot(t,v.median_star_ppm,'.-',ms=7,lw=1.1,color=rust)
    b.plot(t,v.linear_star_ppm,'.-',ms=7,lw=1.1,color=teal)
    k=fits[(fits.quarter==q)&(fits.episode==e)&(fits.component=='direct')].iloc[0]
    b.text(.028,.71,f'{k.median_star_ppm:+.0f} ppm',color=rust,weight='bold',transform=b.transAxes)
    b.text(.028,.591,f'{k.line_star_ppm:+.0f} ppm',color=teal,weight='bold',transform=b.transAxes)
    b.text(.028,.852,'Window mean',fontsize=9,color=muted,transform=b.transAxes)
    b.set_ylim(-2300,3500)
    if i:
        for ax in a,b:ax.set_xlabel('Hours from predicted entry')
fig.legend(handles=[Patch(color=shade,label='Predicted window'),Line2D([],[],marker='o',ms=5,color=blue,lw=0,label='1 min data in 20 min bins'),
    Line2D([],[],marker='o',ms=5,color=muted,markerfacecolor='white',lw=0,label='Excluded long samples'),
    Line2D([],[],color=rust,lw=2,label='Rolling median'),Line2D([],[],color=teal,lw=2,label='Local straight line')],
    frameon=False,loc='lower center',bbox_to_anchor=(.5,.04),ncol=5,fontsize=10)
fig.savefig(ROOT/'windows.png',dpi=180,facecolor='white')
plt.close(fig)

p=pd.read_csv(ROOT/'images.csv')
fig,axes=plt.subplots(2,4,figsize=(11.5,6.2))
fig.subplots_adjust(left=.07,right=.97,top=.77,bottom=.11,wspace=.12,hspace=.22)
fig.text(.032,.922,'Did the excess have the shape of the star?',fontsize=18,weight='bold')
fig.text(.032,.856,'Kepler-27  /  Each image is scaled to its own largest absolute pixel. The outline marks the photometric aperture.',color=muted)
for i,(q,e) in enumerate([(10,3),(15,10)]):
    z=p[(p.quarter==q)&(p.episode==e)&(p.component=='direct')]
    for j,(key,title) in enumerate([('median','Mean stellar image'),('transit','Light lost in transits'),
                      ('measured','Window residual'),('motion','Fitted pointing effect')]):
        a=axes[i,j]
        y=z.pivot(index='y',columns='x',values=key).to_numpy()
        y=y/np.nanmax(abs(y))
        a.imshow(y,origin='lower',cmap='RdBu_r',vmin=-1,vmax=1,interpolation='nearest')
        s=set(zip(z.x[z.aperture],z.y[z.aperture]))
        for x,t in s:
            for dx,dy in [(1,0),(0,1),(-1,0),(0,-1)]:
                if (x+dx,t+dy) in s:continue
                a.plot([x+.5*dx+.5*dy,x+.5*dx-.5*dy],[t+.5*dy+.5*dx,t+.5*dy-.5*dx],color='#172632',lw=1.7)
        a.set_xticks([])
        a.set_yticks([])
        for spine in a.spines.values():spine.set_visible(False)
        if not i:a.set_title(title.replace('Mean','Median'),weight='bold',fontsize=11,pad=10)
        if not j:a.set_ylabel(f'Q{q}',rotation=0,ha='right',labelpad=9,fontsize=12,weight='bold')
fig.text(.5,.041,'Red indicates positive values, blue negative. Transit images are signed so that lost starlight is positive.',ha='center',color=muted,fontsize=10)
fig.savefig(ROOT/'shapes.png',dpi=170,facecolor='white')
