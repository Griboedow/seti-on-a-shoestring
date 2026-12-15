"""Visual check of each independent prediction and the sensitivity curve."""
from archive import np,pd,ROOT
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

def draw():
    d=pd.read_csv(ROOT/'validation.csv').sort_values('min_w4')
    p=pd.read_csv(ROOT/'power.csv',dtype={'K':str})
    dark='#16374A'
    orange='#b84517'
    teal='#007A77'
    pale='#c6d6dc'
    plt.rcParams.update({'text.color':dark,'axes.labelcolor':dark,'ytick.color':dark,
                         'xtick.color':dark,'axes.spines.top':False,'axes.spines.right':False,
                         'axes.spines.left':False,'axes.edgecolor':pale,'font.size':10.5})
    fig,(a,b)=plt.subplots(1,2,figsize=(11.6,4.65),gridspec_kw={'width_ratios':[1.18,1]})
    fig.subplots_adjust(left=.125,right=.97,top=.75,bottom=.22,wspace=.31)
    fig.text(.028,.91,'Seven dim giants fell below the predicted heat output',weight='bold',size=18)
    y=np.arange(len(d))
    a.set_title('22 μm flux by Kepler ID',loc='left',size=12,weight='bold',pad=14)
    a.set_xscale('log')
    a.set_xlim(.85,700)
    a.hlines(y,d.up4,d.min_w4,color=pale,lw=2.7,zorder=1)
    a.scatter(d.up4,y,s=58,color=teal,marker='<',zorder=2)
    a.scatter(d.min_w4,y,s=55,color=orange,marker='o',zorder=2)
    a.set_yticks(y,d.KIC.astype(str))
    a.set_ylim(-.6,len(d)-.4)
    a.set_xticks([1,3,10,30,100,300],['1','3','10','30','100','300'])
    a.set_xlabel('Flux density (mJy)')
    a.text(.03,1.005,'◀  WISE upper estimate',color=teal,size=9.6,transform=a.transAxes)
    a.text(.54,1.005,'●  Predicted floor',color=orange,size=9.6,transform=a.transAxes)
    a.tick_params(axis='y',length=0,pad=8)
    b.set_title('Simulated screens on 7,194 giants',loc='left',size=11.2,weight='bold',pad=14)
    q=p.groupby('intercepted')
    x=100*q.selected.mean().index.to_numpy()
    b.plot(x,100*q.selected.mean()/q.stars.mean(),color='#698493',
           marker='o',ms=4,ls='--',label='Dimming alone')
    b.plot(x,100*q.fraction.mean(),color=teal,lw=2,marker='o',ms=5,label='Full test, five heat spectra')
    b.fill_between(x,100*q.fraction.min(),100*q.fraction.max(),color=teal,alpha=.27)
    b.set_ylim(-3,105)
    b.set_xlabel('Starlight intercepted (%)')
    b.set_ylabel('Recovered (%)')
    b.set_xlim(-1,51)
    b.grid(axis='y',color=pale,alpha=.5)
    b.legend(loc='lower right',frameon=False,fontsize=9.3)
    fig.text(.028,.033,'The floor allows any mixture of 150–450 K blackbodies. WISE includes the star. Simulations hold catalogue coverage fixed.',size=10)
    fig.savefig(ROOT/'recovery.png',dpi=165)
    plt.close(fig)
if __name__=='__main__':draw()
