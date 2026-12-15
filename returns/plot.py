"""Plot measured ranks and injected short-burst recovery on the same backgrounds."""
from confirm import *
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

def clock_orders():
    r=snap.loc[2906]
    c=pd.read_csv(NETWORK/'blocks.csv')
    b=c[(c.first_row<=r.start)&(c.first_row+c.rows>=r.stop)].iloc[0]
    with np.load(NETWORK/'reduced'/b.block) as data:
        i=slice(int(r.start-b.first_row),int(r.stop-b.first_row))
        y=data['freq'][i].astype(float)
        k=np.rint(y/999982.39).astype(int)
        delta=y-k*999982.39
        d=pd.DataFrame(dict(hz=y,order=k,offset=delta,rate=data['drift'][i],snr=data['snr'][i]))
    u=d[abs(d.offset)<80].sort_values('order')
    assert len(u)==21
    u.to_csv(ROOT/'orders.csv',index=False,float_format='%.12g')

def draw():
    x=pd.read_csv(ROOT/'checks.csv')
    y=pd.read_csv(ROOT/'bursts.csv')
    q=pd.read_csv(ROOT/'burst_injection.csv').groupby(['duration','height']).sum(numeric_only=True)
    colors=['#2e578a','#087e80','#b34a22','#142d45']
    blue,teal,amber,ink=colors
    plt.rcParams.update({'font.size':10,'text.color':ink,'axes.labelcolor':ink,'axes.spines.top':False,
        'axes.spines.right':False,'axes.edgecolor':'#9baec0','xtick.color':ink,'ytick.color':ink})
    fig,(a,b)=plt.subplots(1,2,figsize=(11.6,5.1),gridspec_kw={'width_ratios':[1.25,1]})
    fig.subplots_adjust(left=.113,bottom=.22,right=.977,top=.75,wspace=.31)
    fig.text(.032,.93,'Two ways to look for a second transmission',size=17,weight='bold')
    fig.text(.033,.86,'For eight stars, the first radio observation predicted a frequency on a later date. None reached the shaded region.',size=11)
    a.set_title('Later observations',loc='left',size=11,weight='bold',pad=10)
    a.axvspan(.0035,CUT,color='#f4d8c8',alpha=.8)
    a.axvline(CUT,color=amber,ls='--',lw=1)
    for i,(u,c,m,label) in enumerate([(x,blue,'o','Steady'),(y,teal,'D','Burst')]):
        v=u[u.date=='late'].iloc[::-1]
        z=v.on_rank if not i else v['rank']
        a.scatter(z,np.arange(8)+(.13 if i else -.13),s=40,c=c,marker=m,edgecolors='white',lw=.6,zorder=3,label=label)
    a.set(yticks=np.arange(8),yticklabels=v.star,xscale='log',ylim=(-.65,7.65),xlim=(.0035,1.1))
    a.set_xticks([.005,.01,.03,.1,.3,1],['0.5','1','3','10','30','100'])
    a.set_xlabel('Upper rank on target (%)    ·    smaller is stronger')
    a.grid(axis='y',color='#e4edf1')
    a.legend(frameon=False,loc='lower left',bbox_to_anchor=(.1,.03))
    b.set_title('Recovery of artificial bursts',loc='left',size=11,weight='bold',pad=10)
    i=np.arange(4)
    for j,k in enumerate(['steady','burst']):
        h=q.xs(10,level='height')
        val=100*h[k]/h.n
        rect=b.bar(i+(j-.5)*.37,val,width=.35,color=colors[j],label=k.title(),zorder=3)
        b.bar_label(rect,fmt='%.0f%%',padding=3,fontsize=9)
    b.set(xlabel='Duration in integrations (about 18 s each)',ylabel='Recovered (%)',ylim=(0,102))
    b.set_xticks(i,[1,2,4,8])
    b.grid(axis='y',color='#e4edf1')
    fig.text(.032,.061,'The left panel shows the signal rank before the comparison-field veto. The right uses all cuts on 1,024 placements per duration at a peak of 10 noise scales.',size=9.25)
    fig.savefig(ROOT/'replay.png',dpi=180)

if __name__=='__main__':
    clock_orders()
    draw()
