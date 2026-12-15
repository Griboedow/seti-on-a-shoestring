"""Expose the per-integration contributions and whole-window ranks."""
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from pathlib import Path

ROOT=Path(__file__).resolve().parent

def run():
    v=pd.read_csv(ROOT/'verdicts.csv')
    r=pd.read_csv(ROOT/'row_scores.csv')
    data=pd.read_csv(ROOT/'local_profiles.csv')
    q=v[v.test=='both'].sort_values('candidate')
    fit=pd.read_csv(ROOT/'on_fits.csv')
    labels=[name.upper().replace('C','c')+'   '+fit.loc[fit.candidate==name,'source'].iloc[0].replace('HIP','HIP ')
            for name in q.candidate]
    ink='#17374b'
    green='#14765f'
    plt.rcParams.update({'text.color':ink,'axes.labelcolor':ink,'xtick.color':ink,'ytick.color':ink,
                         'axes.titleweight':'bold','font.size':10,'axes.edgecolor':'#c6cfd2'})
    fig,ax=plt.subplots(1,4,figsize=(14.5,6.25),gridspec_kw={'width_ratios':[1,1,1.9,.65]})
    fig.subplots_adjust(left=.16,right=.975,bottom=.24,top=.75,wspace=.16)
    fig.text(.045,.908,'Do the lines continue when Green Bank points away?',weight='bold',size=19)
    fig.text(.045,.837,'Six of eight predicted paths rank first across their frequency windows in the two intervening OFF scans combined.',size=11.6)
    for j in [0,1]:
        sel=r[r.scan==[1,3][j]]
        a=ax[j]
        z=sel.pivot(index='candidate',columns='time_row',values='rank_score').to_numpy()
        im=a.imshow(z,aspect='auto',vmin=-3.5,vmax=3.5,cmap='RdBu_r',interpolation='nearest')
        a.set_xticks([0,5,10,15])
        a.set_yticks(range(8),labels if j==0 else ['']*8)
        a.set_xlabel('Time row')
        a.set_title(['First OFF','Second OFF'][j],loc='left',pad=10)
        for i in [3.5,7.5,11.5]:
            a.axvline(i,color='white',lw=1,alpha=.72)
        for i in range(7):
            a.axhline(i+.5,color='white',lw=1.5)
        a.tick_params(axis='y',length=0,pad=10)
    c=fig.colorbar(im,cax=fig.add_axes([.16,.101,.27,.021]),orientation='horizontal',ticks=[-3,0,3])
    c.ax.tick_params(labelsize=9)
    c.set_label('Normal score of the contrast rank',size=9.4)
    a=ax[2]
    a.set_title('Combined score near the prediction',loc='left',pad=10)
    a.set(xlim=(-24,24),ylim=(7.55,-.77),yticks=[],xlabel='Frequency displacement (channels)')
    a.axvline(0,color='#c66530',lw=1.25,ls='--')
    for i,name in enumerate(q.candidate):
        x=data[(data.candidate==name)&(data.test=='both')]
        a.axhline(i,color='#d1dce0',lw=.8)
        a.plot(x.offset,i-.082*x.score,color=green if i>=2 else '#526b80',lw=1.7)
        a.scatter(0,i-.082*x.loc[x.offset==0,'score'].iloc[0],s=22,color='#b8491b',zorder=4)
    a=ax[3]
    a.set_title('Rank',loc='left',pad=10)
    a.set(xlim=(0,1),ylim=(7.55,-.77))
    a.axis('off')
    for i,row in enumerate(q.itertuples()):
        a.text(0,i-.03,f'{row.rank:,} / {row.n_offsets:,}',va='center',color=green if row.passed else ink,
               size=10.4,weight='bold' if row.passed else 'normal')
    fig.text(.485,.093,'The orange marks show the path fixed from ON data alone.\nEach trace uses the same scale. Paired windows can share a visit.',
             fontsize=10,linespacing=1.5)
    fig.savefig(ROOT/'off_paths.png',dpi=150,facecolor='white')
    plt.close(fig)

if __name__=='__main__':
    run()
