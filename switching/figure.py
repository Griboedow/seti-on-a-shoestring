"""Plot measured NEOWISE fluxes against both fixed predictions in physical units."""
from levels import *
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

def draw():
    z=pd.read_csv(ROOT/'predictions.csv',dtype={'name':str})
    data=[pd.read_csv(ROOT/(s+'_visits.csv')) for s in ('early','late')]
    ink='#122e47'
    colors=['#51677a','#00736c']
    plt.rcParams.update({'text.color':ink,'font.size':10,'axes.labelcolor':ink,
                 'xtick.color':ink,'ytick.color':ink,'axes.edgecolor':'#c6cfd6',
                 'axes.spines.top':False,'axes.spines.right':False})
    fig,ax=plt.subplots(3,2,figsize=(11.5,7.15),sharex=True)
    fig.subplots_adjust(left=.12,right=.977,top=.771,bottom=.115,wspace=.18,hspace=.24)
    fig.text(.028,.935,'Do the same infrared levels return?',size=19,weight='bold')
    fig.text(.028,.887,'The two horizontal lines in each panel were fixed before retrieving the later visits. Each measurement is a visit median.',size=11)
    handles=[Line2D([],[],marker='o',ms=5,color=c,ls='',label=l) for c,l in zip(colors,['Selection','Later observations'])]
    handles.append(Line2D([],[],color='#c55c1c',lw=1.5,ls='--',label='Predicted levels'))
    fig.legend(handles=handles,ncol=3,loc='upper left',bbox_to_anchor=(.016,.873),frameon=False)
    for i,r in enumerate(z.itertuples()):
        for j in (1,2):
            a=ax[i,j-1]
            a.axvline(2019,color='#acbdca',lw=1)
            for tag in ('lo','hi'):
                a.axhline(getattr(r,f'{tag}{j}'),color='#c55c1c',ls='--',lw=1.2,zorder=1)
            for k,d in enumerate(data):
                v=d[(d.field==r.field)&(d.slot==0)]
                a.errorbar(2000.+(v.mjd-51544.5)/365.25,v[f'f{j}'],yerr=v[f'e{j}'],fmt='o',
                     capsize=2,ms=4.2,lw=1,color=colors[k],ecolor=colors[k],zorder=3)
            if i==0:a.set_title(['W1   ·   3.4 µm','W2   ·   4.6 µm'][j-1],loc='left',size=12,weight='bold')
            if i==2:a.set_xlabel('Observation year')
            a.tick_params(labelsize=9)
            a.set_xlim(2013.6,2024.95)
            a.set_xticks(np.arange(2014,2025,2))
            if j==1:
                a.set_ylabel('Flux density (mJy)')
                a.text(-.225,.5,r.field,transform=a.transAxes,ha='center',va='center',weight='bold',size=12)
    fig.savefig(ROOT/'visits.png',facecolor='white',dpi=180)
    plt.close(fig)
if __name__=='__main__':draw()
