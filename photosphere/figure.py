"""The two 2MASS scans, Gaia spectral matching and independent infrared predictions."""
from sample import ROOT, SCR, B, np, pd, os
os.environ.setdefault('MPLCONFIGDIR', str(SCR/'mpl'))
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import FixedLocator

INK, MUTED, GREEN, SKY, RED, BLUE = '#142d3e','#496578','#007468','#bcded9','#b94424','#3d6098'
plt.rcParams.update({'font.size':10.2,'axes.spines.right':False,'axes.spines.top':False,
                    'axes.labelcolor':INK,'xtick.color':MUTED,'ytick.color':MUTED,'text.color':INK,
                    'axes.edgecolor':'#cbd7df','axes.titleweight':'bold','axes.titlepad':11,
                    'legend.fontsize':9.2,'legend.frameon':False})


def aperture(ax):
    a = pd.read_csv(ROOT/'apertures.csv')
    d = a[(a.band=='k')&(a.aperture!='_alt')]
    ax.set_title('A   Two 2MASS scans, ten minutes apart',loc='left')
    ax.axhspan(10.630-.022,10.630+.022,color=SKY,alpha=.50,label='Catalogue ±1σ')
    ax.axhline(10.630, color=GREEN,linewidth=1,linestyle='--')
    for (number, g), colour in zip(d.groupby('scan'),[BLUE,RED]):
        ax.plot(g.aperture.astype(int), g.mag,marker='o',ms=4,color=colour,label=f'Scan {number}')
    ax.set(xlabel='Aperture radius (arcsec)',ylabel='Fitted Ks (mag)',ylim=(10.68,10.582),xticks=[2,3,4,5,7])
    ax.ticklabel_format(axis='y',useOffset=False)
    ax.legend(loc='upper left',ncol=3,fontsize=8.5,columnspacing=1.1)


def gaia(ax):
    a = pd.read_csv(ROOT/'spectral_shape.csv')
    x = a.start_nm+10
    ratio = a.new_median
    ax.set_title('B   Gaia spectra relative to the new standards',loc='left')
    ax.fill_between(x,100*(a.new_p16/ratio-1),100*(a.new_p84/ratio-1),color=SKY,label='New, 16–84%')
    ax.axhline(0,color=GREEN,linewidth=.9)
    ax.plot(x,100*(a.earlier_median/ratio-1), color=BLUE,label='Earlier median',lw=1.8)
    ax.plot(x,100*(a.B/ratio-1),color=RED,marker='o',ms=3,label='HD 202410 B',lw=1.5)
    ax.margins(y=.23)
    ax.legend(loc='upper center',ncol=3,columnspacing=1.,fontsize=8.6)
    ax.set(xlabel='Wavelength (nm)',ylabel='Normalized flux difference (%)',xlim=(596,1004))


def d6(ax):
    table = pd.read_csv(ROOT/'comparison.csv')
    d = table[(table['mode']=='main')& ~table.subsample]
    loo = pd.read_csv(ROOT/'omitted.csv')
    ax.set_title('C   D6 at 4.45–4.98 μm',loc='left')
    ax.axvline(0,color=MUTED,linestyle='--',linewidth=.9)
    labels = ['RP','Ks','RP + colour','Ks + colour']
    for i,anchor in enumerate(['RPmag','Ksmag','RP_W2_pred','Ks_W2_pred']):
        y = 3-i
        x = loo[(loo['mode']=='main')&(loo.anchor==anchor)].sort_values('ratio')
        dx = np.resize([0., .095,-.095],len(x))
        val = 100*(x.ratio-1)
        regular = val.to_numpy()<10
        assert (~regular).sum()==1 and val.iloc[-1]>90
        ax.scatter(val[regular],y+dx[regular],s=20,color=GREEN,alpha=.66,linewidth=0,zorder=2)
        ax.scatter(10.,y,marker='>',s=34,color=GREEN,linewidth=0,zorder=3)
        ax.text(10.5,y,f'{val.iloc[-1]:+.0f}%',color=GREEN,va='center',fontsize=8.6)
        pair = d[d.anchor==anchor].set_index('release')
        for z,release,m in [(.20,'dr1','o'),(-.20,'qr3','s')]:
            r = pair.loc[release]
            ax.scatter(100*(r.predicted600-1),y+z,marker='|',s=46,linewidth=2,color=BLUE,zorder=4)
            ax.scatter(100*(r.ratio-1),y+z,marker=m,s=46,color=RED,edgecolor='white',linewidth=.6,zorder=5)
    ax.set(xlabel='Light above stellar estimate (%)',xlim=(-6.5,13.8),xticks=[-6,-4,-2,0,2,4,6,8],
           yticks=range(3,-1,-1),yticklabels=labels,ylim=(-.55,4.2))
    legend = [Line2D([],[],marker=m,linestyle='none',color=c,ms=z,label=t)
              for c,m,z,t in [(GREEN,'o',5,'Standards'),(RED,'o',6,'B, DR1'),(RED,'s',6,'B, QR3'),
                              (BLUE,'|',9,'600 K')]]
    ax.legend(handles=legend,loc='upper center',ncol=4,fontsize=8.4,columnspacing=1.,handletextpad=.1)


def w3(ax):
    d = pd.read_csv(ROOT/'held_out.csv').RP_W3_delta.dropna()
    v = pd.read_csv(ROOT/'validation.csv')
    r = v[(v['mode']=='optical600')&(v.estimate=='RP_W3')&(v.cut=='available')].iloc[0]
    ax.set_title('D   WISE W3 from Gaia colours alone',loc='left')
    bins = np.arange(-.4125,.4626,.025)
    xx = np.clip(d.to_numpy(),bins[0],bins[-1])
    ax.hist(xx,bins=bins,color=SKY,edgecolor='white',linewidth=.7,log=True)
    ax.axvline(r.two_source_resid,color=RED,lw=2,label='B, two-source fit')
    ax.axvline(r.residual,color=RED,lw=1.4,ls='--',label='B, catalogue')
    ax.set(xlabel='Predicted minus measured W3 (mag)',ylabel='Field stars per bin',
           xlim=(bins[0],bins[-1]),ylim=(.7,480))
    ax.text(.04,.91,f'{len(d)} field stars',transform=ax.transAxes,fontsize=9.4,color=MUTED)
    ax.legend(loc='upper left',bbox_to_anchor=(.015,.87),fontsize=8.5,handlelength=1.4)


def draw():
    fig,axes = plt.subplots(2,2,figsize=(12,8.35))
    fig.subplots_adjust(left=.103,right=.978,bottom=.12,top=.942,hspace=.455,wspace=.265)
    for ax,fn in zip(axes.flat,[aperture,gaia,d6,w3]):
        ax.set_axisbelow(True)
        ax.grid(axis='y',color='#e7edf1')
        fn(ax)
    fig.text(.103,.024,'C   Triangles mark a blended standard beyond the axis.   '
             'D   End bins include the tails. Only B has a second source fitted here.',color=MUTED,fontsize=9.)
    fig.savefig(ROOT/'comparison.png',dpi=180)
    plt.close(fig)


if __name__ == '__main__':
    draw()
