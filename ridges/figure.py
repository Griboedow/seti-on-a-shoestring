"""Show comparison power and the frequency-transfer check on MLc6."""
from read_archive import *
from tracks import normalize,times
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
def main():
    navy='#122942';grey='#526777';teal='#007c79';gold='#be4c1a'
    plt.rcParams.update({'text.color':navy,'axes.labelcolor':grey,'axes.titlecolor':navy,
        'ytick.color':grey,'xtick.color':grey,'font.size':10.2,'axes.spines.top':False,
        'axes.spines.right':False,'axes.spines.left':False,'axes.edgecolor':'#b9c9d1','axes.titlepad':13})
    fig=plt.figure(figsize=(13,8.2),facecolor='white')
    fig.text(.054,.938,'Do the lines vanish when the telescope looks away?',fontsize=20,weight='bold')
    fig.text(.054,.894,'Green Bank Telescope   /   Eight radio candidates   /   Each target visit is followed by a different pointing',color=grey,fontsize=11.4)
    a=fig.add_axes([.107,.488,.357,.300])
    p=pd.read_csv(ROOT/'validation.csv')
    v=p[p['mode']=='linear']
    w=p[p['mode']=='hermite']
    names=[s.replace('mlc','MLc') for s in v.candidate]
    x=np.arange(len(v))
    a.set_title('A    Power in the two intervening scans',loc='left',fontsize=12,weight='bold')
    a.hlines(x,0,v.z,color='#cee6e2',lw=6)
    a.scatter(v.z,x,color=teal,s=48,label='Linear prediction',zorder=3)
    a.scatter(w.z,x,edgecolor=gold,facecolor='white',s=32,lw=1.6,label='Curved prediction',zorder=4)
    a.set_yticks(x,names)
    a.set_ylim(7.7,-.65);a.tick_params(axis='y',length=0,pad=7)
    a.grid(axis='x',alpha=.2);a.set_xlim(0,11.4)
    a.set_xlabel('Combined power relative to shifted tracks (robust scale)')
    a.legend(frameon=False,fontsize=9,bbox_to_anchor=(0.,-.23),loc='upper left',ncol=2,borderaxespad=0)
    b=fig.add_axes([.593,.488,.353,.300])
    b.set_title('B    Predicting MLc6 from 61 MHz away',loc='left',fontsize=12,weight='bold')
    data,d=read()
    r=pd.read_csv(ROOT/'anchor_test.csv')
    rg=d[d.candidate=='mlc6']
    cmap=LinearSegmentedColormap.from_list('water',['#0a1f34','#124867','#2d8e94','#7dd3ba','#ffe490','#fff9ec'])
    offsets=np.linspace(-77,77,301)
    labels=[]
    for row in r.itertuples():
        g=rg.iloc[row.scan]
        c=2047+(row.predicted_hz-g.mid_MHz*1.e6+row.predicted_drift*(times(g)-g.start_seconds))/g.channel_hz
        z=normalize(data['mlc6'][row.scan])
        section=np.stack([np.interp(j+offsets/g.channel_hz,np.arange(4096),a0) for j,a0 in zip(c,z)])
        b.imshow(section,aspect='auto',origin='upper',extent=[-77,77,row.scan+.477,row.scan-.477],
            vmin=-1.5,vmax=5.,cmap=cmap,interpolation='nearest')
        labels.append(('Target' if not row.scan%2 else 'Other')+'  '+row.source[3:])
    b.set_ylim(5.5,-.5)
    b.set_yticks(np.arange(6),labels,fontsize=9)
    b.tick_params(axis='y',length=0,pad=5)
    b.set_xlabel('Frequency relative to the 919/880 prediction (Hz)')
    b.set_xticks(np.arange(-60,61,20))
    b.text(.0,-.268,'Each strip shows 16 integrations. Brighter pixels have more power.',transform=b.transAxes,fontsize=9,color=grey)
    c=fig.add_axes([.107,.134,.839,.167])
    c.set_title('C    Power after aligning the three other directions with the distant line',loc='left',fontsize=12,weight='bold')
    profile=pd.read_csv(ROOT/'anchor_profiles.csv')
    part=profile[profile.scan%2==1]
    c.axvline(0,color=gold,lw=1.4,ls='--',label='Predicted frequency')
    for s,g in part.groupby('scan'):
        c.plot(g.delta_hz,g.score,lw=1.,color='#849eb0',alpha=.7)
    h=part.groupby('delta_hz').score.mean()
    c.plot(h.index,h,lw=2.3,color=teal,label='Mean of the three profiles')
    c.axhline(0,color=grey,lw=.5,alpha=.4)
    c.set_xlim(-77,77);c.set_xticks(np.arange(-60,61,20))
    c.set_ylabel('Track score');c.set_xlabel('Frequency offset (Hz)')
    c.legend(frameon=False,loc='upper right',fontsize=9)
    fig.text(.054,.028,'Ma et al. (2023) candidate strips and Breakthrough Listen GBT archive. Scores describe translated-frequency controls. Scans are correlated.',color=grey,fontsize=9.5)
    fig.savefig(ROOT/'continuation.png',dpi=155,facecolor='white')
    plt.close(fig)
if __name__=='__main__':main()
