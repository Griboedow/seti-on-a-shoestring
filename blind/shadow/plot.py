"""Reproduce the two-panel figure from the reduced data."""
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.ticker import PercentFormatter,MaxNLocator
import numpy as np
from measure import HERE,Study,RING

INK = '#182a42'
RED = '#ae3d2c'
BLUE = '#23658b'
GRAY = '#465b70'


def main():
    s = Study()
    result,scores,_ = s.test_loss('narrow')
    plt.rcParams.update({'font.size':11,'axes.edgecolor':'#7890a3','axes.labelcolor':INK,
                         'xtick.color':INK,'ytick.color':INK,'text.color':INK,
                         'font.family':'DejaVu Sans'})
    f = plt.figure(figsize=(11.4,6.1),facecolor='white')
    f.text(.066,.925,'HD 107146   /   A moving ring against a distant galaxy',
           fontsize=18,weight='bold')
    f.text(.066,.868,'Hubble STIS   •   24 target views   •   Six visits from March 2017 to May 2019',
           fontsize=11,color=GRAY)
    a = f.add_axes([.071,.205,.317,.592])
    b = f.add_axes([.491,.205,.478,.592])
    cmap = LinearSegmentedColormap.from_list('sky',['#0b172b','#243759','#585d85','#c3acaa','#fff2d6'])
    a.imshow(np.arcsinh(s.light/.018),origin='lower',extent=(-1.025,1.025,-1.025,1.025),
             cmap=cmap,vmin=0,vmax=3.7)
    a.add_patch(plt.Circle((0,0),.9,fill=False,color='white',alpha=.6,lw=1))
    u,v = s.center[:2].mean(axis=0)
    h = np.array([-.9,.9])/np.hypot(u,v)
    a.plot(u*h,v*h,'--',lw=1.5,color='#112434',alpha=.7)
    a.plot(u*h,v*h,':',lw=1.3,color='white')
    for i,r in enumerate(s.r):
        a.contour(s.e,s.n,r,levels=[RING],colors=['#ffba63' if i<2 else '#73ecdd'],
                  linewidths=[2.5 if i in (0,5) else .95],alpha=1 if i in (0,5) else .72)
    a.text(.92,.9,'2017',color='#ffcb84',ha='left',va='top',weight='bold',
           bbox=dict(facecolor='#0e1e33',edgecolor='none',alpha=.88,pad=1))
    a.text(-.92,.9,'2019',color='#88f2df',ha='right',va='top',weight='bold')
    a.text(-.59,-.41,'Train',color='white',ha='center',fontsize=10)
    a.text(.37,-.66,'Test',color='white',ha='center',fontsize=10)
    a.set(xlim=(1,-1),ylim=(-1,1),xticks=[.8,.4,0,-.4,-.8],yticks=[-.8,-.4,0,.4,.8],
          xlabel='East offset (arcsec)',ylabel='North offset (arcsec)')
    a.set_title('Predicted 118 au ridge',loc='left',fontsize=13,weight='bold',pad=10)
    b.hist(scores,bins=np.arange(-.25,.476,.025),color='#90b9cf',edgecolor='white',linewidth=1,zorder=2)
    v,c = result['validation'],result['date_q99']
    b.axvline(v,color=RED,lw=2.3,zorder=3)
    b.axvline(c,color=BLUE,lw=2,linestyle=(0,(4,2)),zorder=3)
    b.text(v+.009,.936,f'Observed {v:.1%}'.replace('-','−'),color=RED,weight='bold',
           transform=b.get_xaxis_transform(),ha='left',va='top')
    b.text(c-.009,.813,f'99th percentile {c:.1%}',color=BLUE,weight='bold',
           transform=b.get_xaxis_transform(),ha='right',va='top')
    b.spines[['top','right']].set_visible(False)
    b.set(xlim=(-.25,.45),xlabel='Fitted peak loss on the test side',ylabel='Date assignments')
    b.set_ylim(0,b.get_ylim()[1]*1.3)
    b.xaxis.set_major_formatter(PercentFormatter(1,0))
    b.yaxis.set_major_locator(MaxNLocator(6,integer=True))
    b.grid(axis='y',color='#d9e3eb',lw=1,zorder=1)
    b.set_title('Validation with all 720 date assignments',loc='left',fontsize=13,weight='bold',pad=10)
    f.text(.066,.055,'The curves show modeled positions over 2017 galaxy light. The observed slope has the wrong sign for dimming.',
           fontsize=10.4,color=GRAY)
    f.savefig(HERE/'shadow.png',dpi=150,metadata={'Software':'matplotlib'})


if __name__=='__main__':
    main()
