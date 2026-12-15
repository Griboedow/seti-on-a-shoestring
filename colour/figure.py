"""Plot measured ratios, the prior dust prediction and one point per control star."""
from spectrum import *
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

def render():
    z=pd.read_csv(ROOT/'target.csv')
    s=pd.read_csv(ROOT/'comparison.csv',dtype={'id':str})
    c=pd.read_csv(ROOT/'spectrum.csv')
    colors={'dr1':'#00736c','qr3':'#7254b1'}
    ink='#142b40'
    plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False,
        'text.color':ink,'axes.labelcolor':ink,'xtick.color':ink,'ytick.color':ink})
    fig,ax=plt.subplots(2,2,figsize=(11.2,6.6),height_ratios=[2.5,1.05],gridspec_kw={'wspace':.19,'hspace':.52})
    fig.subplots_adjust(left=.085,right=.97,bottom=.14,top=.76)
    fig.text(.085,.927,'LHS 1817 at its current position',size=19,weight='bold')
    fig.text(.085,.878,'SPHEREx flux relative to stars matched in colour, brightness and sky position, scaled to the same Kₛ',size=11)
    for i,det in enumerate((5,6)):
        a,b=ax[:,i]
        g=c[c.det==det]
        v=z[z.det==det]
        q=s[s.det==det]
        others=q[q.id!=ID]
        lo,hi=np.quantile(others.ratio,[.16,.84])
        a.axhspan(100*(lo-1),100*(hi-1),color='#e4e9ef')
        a.axhline(0,color='#8796a3',lw=1)
        a.plot(g.micron,100*g.add_mJy/g.star_mJy,color='#cc5e23',lw=2.2)
        for tag,hgroup in v.groupby('release'):
            a.scatter(hgroup.wave,100*(hgroup.ratio-1),s=23,alpha=.84,color=colors[tag],
                    edgecolor='white',linewidth=.45,zorder=4,marker='o' if tag=='dr1' else '^')
        a.set_title('Detector '+str(det),loc='left',size=12,fontweight='bold')
        a.set_xlabel('Wavelength (µm)')
        a.set_xlim(INTERVAL[det])
        if i==0:a.set_ylabel('Flux difference (%)')
        b.axvline(0,color='#8796a3',lw=1)
        b.scatter(100*(others.ratio-1),np.ones(len(others)),s=38,facecolor='#526b80',alpha=.8,edgecolor='white',linewidth=.4)
        b.scatter(100*(others.injected_p50-1),np.zeros(len(others)),s=38,facecolor='#cc5e23',alpha=.8,edgecolor='white',linewidth=.4)
        for r in q[q.id==ID].itertuples():
            if np.isfinite(r.ratio):
                b.axvline(100*(r.ratio-1),color=colors[r.release],lw=2,ls='-' if r.release=='dr1' else '--')
        b.set_ylim(-.6,1.6)
        b.set_yticks([0,1],['+ ring','Stars'])
        b.set_xlabel('Median difference per star (%)')
        b.set_title(f'{len(others)} comparison stars',loc='left',size=11,weight='bold')
    common=[min(a.get_ylim()[0] for a in ax[0]),max(a.get_ylim()[1] for a in ax[0])]
    for a in ax[0]:a.set_ylim(common)
    handles=[Line2D([],[],color=colors[k],marker=m,ls=ls,label='LHS 1817 '+k.upper()) for k,m,ls in [('dr1','o','-'),('qr3','^','--')]]
    handles.extend([Line2D([],[],color='#cc5e23',lw=2,label='2010 ring prediction'),
                    Line2D([],[],color='#e4e9ef',lw=8,label='Central 68% of controls')])
    fig.legend(handles=handles,ncol=4,frameon=False,bbox_to_anchor=(.075,.86),loc='upper left',fontsize=10)
    fig.text(.085,.025,'Each lower row uses the same stars. Orange points include the predicted ring added to their measured spectra.',size=9)
    fig.savefig(ROOT/'comparison.png',dpi=180,facecolor='white')
    plt.close(fig)

if __name__=='__main__':render()
