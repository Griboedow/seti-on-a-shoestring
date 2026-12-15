"""Plot corrected flux. Report the two-reduction, high-pass statistic separately."""
from binaries import template,ROOT,pd,np,load
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

ink='#172c44'
teal='#087d75'
rust='#c05125'
plt.rcParams.update({'text.color':ink,'axes.labelcolor':ink,'axes.edgecolor':'#c3d1db',
                     'xtick.color':'#3e5366','ytick.color':'#3e5366','font.size':10})
fig,grid=plt.subplots(2,2,figsize=(10.8,6.6),sharex=True)
fig.subplots_adjust(left=.095,right=.973,bottom=.152,top=.75,wspace=.22,hspace=.32)
fig.text(.055,.927,'Other eclipses predict the apparent match',size=19,weight='bold')
fig.text(.055,.873,'TIC 320506144   /   TESS corrected light   /   9.37-hour binary cycle',size=12)
r=next(pd.read_csv(ROOT/'predictions.csv').itertuples())
assert r.tic==320506144
for j,k in enumerate('12'):
    data=load(r,k,False)
    t,y,scale=data
    _,_,parts=template(data)
    residual=parts[1]
    use=abs(t/scale)<160.
    normal=np.median(y[1])
    y0=(y[1,use]/normal-1.)*100.
    delta=(residual[1,use]-np.median(residual[1]))/normal*100.
    x=t[use]/scale
    ax,bx=grid[:,j]
    ax.set_title('Passage %d   ·   Sector %d'%(j+1,getattr(r,'sector'+k)),loc='left',size=11,weight='bold')
    ax.plot(x,y0-delta,c=rust,lw=2.2)
    ax.scatter(x,y0,c=ink,s=9,zorder=3)
    bx.axhline(0,color='#9daebd',lw=1.)
    bx.plot(x,delta,c=teal,lw=1.,marker='o',ms=2.4)
    bx.set_xlabel('Position along path (equivalent minutes)')
    for a in (ax,bx):
        a.set_xlim(-155,155)
        a.axvspan(-20.,20.,color='#e8eef4',zorder=-2)
        a.set_xticks(np.arange(-150.,151.,50.))
        a.spines[['top','right']].set_visible(False)
        a.grid(axis='y',alpha=.15)
        a.tick_params(length=3)
for sub in grid:
    lim=[a.get_ylim() for a in sub]
    for a in sub:a.set_ylim(min(q[0] for q in lim),max(q[1] for q in lim))
grid[0,0].set_ylabel('Relative flux (%)')
grid[1,0].set_ylabel('Residual (%)')
fig.legend([Line2D([],[],marker='o',lw=0,color=ink,ms=5),Line2D([],[],lw=2,color=rust),
            Line2D([],[],lw=2,color=teal),Line2D([],[],lw=8,color='#e8eef4')],
           ['Measured','Model from other cycles','Measured minus model','Unused gap'],loc='upper left',
           ncol=4,frameon=False,bbox_to_anchor=(.048,.846))
fig.text(.055,.035,'The second-half correlation falls from 0.73 to 0.004 after removing the binary cycle. The residual panels use a finer scale.',size=10)
fig.savefig(ROOT/'cycles.png',dpi=166)
