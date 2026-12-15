"""Show each eligible star, the three target epochs and changes with extraction."""
from pathlib import Path
import numpy as np,pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ROOT=Path(__file__).resolve().parent
def read(name):return pd.read_csv(ROOT/name,dtype={'id':str})
a=read('comparison.csv')
b=read('seasons.csv')
b=b[b.eligible]
q=read('aperture_summary.csv')
t=read('../colour/edge.csv')
t=t[(t.id=='1005873614080407296')&(t.width==.045)]
c='#235276'
teal='#087d75'
amber='#c24819'
grey='#556b7c'
plt.rcParams.update({'font.size':10,'axes.titleweight':'bold','axes.titlelocation':'left',
    'axes.spines.right':False,'axes.spines.top':False,'axes.edgecolor':'#c6cfd7',
    'axes.labelcolor':'#384b5c','xtick.color':'#3e5061','ytick.color':'#3e5061'})
fig,(ax,bx)=plt.subplots(1,2,figsize=(11.6,4.85),gridspec_kw={'width_ratios':[1.2,1]})
fig.subplots_adjust(left=.085,right=.974,bottom=.22,top=.81,wspace=.31)
fig.text(.085,.927,'LHS 1817   /   Rise at the red end of the spectrum',size=16,weight='bold',color='#17374e')
ax.set_title('A   By release and observing season',pad=14)
bx.set_title('B   Sensitivity to aperture size',pad=14)
for axis in [ax,bx]:
    axis.grid(axis='y',color='#e4eaef',linewidth=.75)
    axis.set_axisbelow(True)
    axis.tick_params(length=0,pad=6)
    axis.xaxis.labelpad=8
    axis.axhline(0,color='#9cacb6',lw=.8)
ax.set_ylabel('Rise above 4.80 μm (%)')
ax.set_xlim(-.60,1.96)
ax.set_xticks([0.,1.26],['85 other stars','92 seasons'])
def swarm(values,x0):
    # Stack points at their measured y coordinate.
    last=[]
    for y in sorted(values*100):
        k=next((k for k,end in enumerate(last) if end<y-.24),len(last))
        if k==len(last):last.append(y)
        else:last[k]=y
        offset=((k+1)//2)*(-1 if k%2 else 1)*.056
        ax.scatter(x0+offset,y,c=teal,s=18,alpha=.72,edgecolor='none')
swarm(a.contrast,-.06)
swarm(b.contrast,1.12)
for e,u,y in [('dr1',.33,3.35),('qr3',.33,4.2),('visit1',1.52,1.91),('visit2',1.52,5.41),('visit3',1.52,4.02)]:
    v=t[t.epoch==e].contrast.item()*100
    ax.scatter(u,v,c=amber,s=36,marker='D')
    s=e.upper() if e[:1]!='v' else 'Visit '+e[-1]
    ax.text(u+.073,y,s,ha='left',va='center',color=amber,fontsize=9)
ax.set_ylim(min(-3.,b.contrast.min()*100-.45),6.4)
for epoch,method,style,col,label in [('dr1','aperture','o-',amber,'LHS 1817, DR1'),
                                     ('qr3','aperture','D--',c,'LHS 1817, QR3')]:
    v=q[(q.epoch==epoch)&(q.method==method)].sort_values('radius')
    bx.plot(v.radius,100*v.contrast,style,color=col,label=label,lw=2,ms=5)
v=q[(q.epoch=='dr1')&(q.method=='aperture')].sort_values('radius')
bx.plot(v.radius,100*v.largest,'s:',color=teal,lw=2,ms=5,label='Highest comparison')
bx.set(xlabel='Aperture radius (pixels)',ylabel='Rise above 4.80 μm (%)',xticks=v.radius)
bx.set_xlim(1.63,2.87)
bx.set_ylim(0,7.)
bx.legend(loc='lower left',bbox_to_anchor=(0.,.025),frameon=False,fontsize=9)
fig.text(.085,.03,'SPHEREx   /   Median flux relative to a 20-star reference, 4.80–4.98 μm versus 4.45–4.80 μm. The split was chosen after seeing LHS 1817.',c=grey,fontsize=9)
fig.savefig(ROOT/'edge.png',dpi=155,facecolor='white')
