"""Stellar screen and the follow-up test at the old sky position."""
import json
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import PercentFormatter
import numpy as np
import pandas as pd
from pathlib import Path
ROOT=Path(__file__).resolve().parent

def run():
    d=pd.read_csv(ROOT/'scores.csv')
    p=d[d.primary]
    audit=pd.read_csv(ROOT/'audit.csv').set_index('main_id')
    f=pd.read_csv(ROOT/'late_fits.csv')
    point=f[f.angle==0]
    med=f.groupby('angle').ratio.median()
    c=pd.read_csv(ROOT/'thermal_check.csv')
    ink='#17374b'
    blue='#2079a0'
    orange='#c65727'
    green='#11836b'
    plt.rcParams.update({'font.size':10,'axes.titleweight':'bold','axes.labelcolor':ink,
                         'text.color':ink,'axes.edgecolor':'#A6B7C1','xtick.color':ink,
                         'ytick.color':ink,'axes.spines.top':False,'axes.spines.right':False})
    fig,ax=plt.subplots(1,3,figsize=(14,5.2),gridspec_kw={'width_ratios':[1.1,1,1.05]})
    fig.subplots_adjust(left=.065,right=.985,wspace=.31,top=.75,bottom=.22)
    fig.text(.055,.91,'Nearby stars with excess infrared light',fontsize=20,weight='bold')
    fig.text(.055,.837,'No primary-sample star passes both cuts. LHS 1817, a close binary outside that sample, warrants a separate test.',fontsize=12)
    a=ax[0]
    a.set_title('312 stars within 20 pc',loc='left',pad=10)
    a.axhline(.25,ls='--',color=orange,lw=1)
    a.axvline(.15,ls='--',color=orange,lw=1)
    a.scatter(p.delta3,p.delta4,s=13,alpha=.72,color=blue,lw=0)
    a.set(xlim=(-.2,.35),ylim=(-.57,.63),xlabel='Ks − W3 residual (mag)',ylabel='Ks − W4 residual (mag)')
    for label,caption,color,dx,dy in [('G 249-36','LHS 1817',orange,.025,.05),('HD 53143','HD 53143',green,-.02,.04)]:
        r=audit.loc[label]
        a.scatter(r.delta3,r.delta4,color=color,marker='D',s=45,edgecolor='white',linewidth=.8,zorder=4)
        a.text(r.delta3+dx,r.delta4+dy,caption,ha='right',weight='bold',color=color)
    a=ax[1]
    a.set_title('If the excess were stationary',loc='left',pad=10)
    a.plot(c.T_K,c.fraction_late_W2,color=orange,lw=2.2)
    for t,dx,dy in [(400,-35,.012),(582,-55,.013)]:
        y=c.loc[c.T_K==t,'fraction_late_W2'].iloc[0]
        a.scatter(t,y,s=45,color=orange,edgecolor='white',zorder=4)
        a.text(t+dx,y+dy,f'{t} K',weight='bold',ha='center',color=orange)
    a.set(xlim=(200,835),ylim=(-.005,.086),xlabel='Emitter temperature (K)',ylabel='Predicted fixed flux / late W2 flux')
    a.yaxis.set_major_formatter(PercentFormatter(1,0))
    a=ax[2]
    a.set_title('2023–2024 W2 measurements',loc='left',pad=10)
    a.axhline(0,color='#9EB1BC',lw=1)
    a.axhline(.034,ls='--',color=orange,lw=1.1)
    rng=np.random.default_rng(216)
    for i,(values,color) in enumerate([(point.ratio,blue),(med[med.index!=0],green),(point.injected_result,orange)]):
        a.scatter(i+rng.uniform(-.17,.17,len(values)),values,color=color,alpha=.7,lw=0,s=26)
        a.hlines(np.median(values),i-.25,i+.25,colors=ink,lw=2.2)
    a.set(xticks=[0,1,2],xticklabels=['2010\nposition','Rotated\ncontrols','Injected\n3.4%'],xlim=(-.47,2.47),ylim=(-.019,.05),
          ylabel='Fitted fixed flux / moving binary flux')
    a.yaxis.set_major_formatter(PercentFormatter(1,0))
    fig.text(.055,.053,'Left panel shows the magnitude cuts. The middle curve is normalized to the W3 residual. The right panel shows 24 frames and eight control medians.',fontsize=10)
    fig.savefig(ROOT/'stellar_test.png',dpi=150,facecolor='white')
    plt.close(fig)

if __name__=='__main__':
    run()
