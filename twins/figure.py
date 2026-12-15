"""Reproduce the diagnostic figure using the saved numerical results."""
import json
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import PercentFormatter
import numpy as np
import pandas as pd
from fetch import ROOT

def run():
    q=pd.read_csv(ROOT/'pair_scores.csv')
    q=q[q.in_primary]
    c=json.loads((ROOT/'correlation_controls.json').read_text())['twins_with_w2']
    b=pd.read_csv(ROOT/'blend_controls.csv')
    b=b[b.radius==5.5]
    ink='#163147'
    blue='#226C9D'
    green='#198073'
    orange='#BF511F'
    plt.rcParams.update({'font.size':10,'axes.titleweight':'bold','axes.labelcolor':ink,
                         'text.color':ink,'axes.edgecolor':'#A6B7C1','xtick.color':ink,
                         'ytick.color':ink,'axes.spines.top':False,'axes.spines.right':False})
    fig,ax=plt.subplots(2,2,figsize=(12,8),gridspec_kw={'height_ratios':[1.25,1]})
    fig.subplots_adjust(left=.126,right=.965,wspace=.40,bottom=.115,top=.858,hspace=.49)
    fig.text(.056,.946,'Wide binaries and warm infrared excess',fontsize=20,weight='bold')
    fig.text(.056,.902,'No two strong detections in the same pair. Two individual stars merit a closer look at contamination.',fontsize=12)
    a=ax[0,0]
    a.axhline(.2,c=orange,lw=1,ls='--')
    a.axvline(.2,c=orange,lw=1,ls='--')
    a.fill_between([.2,.31],.2,.43,color='#FCEADE')
    for sel,color,label in [(~q.twin,'#91A7B4','Other pairs'),(q.twin,blue,'Colour twins')]:
        a.scatter(q.delta_KW3_1[sel],q.delta_KW3_2[sel],s=16,color=color,alpha=.77,
                  edgecolors='none',label=label)
    a.text(.255,.31,'Empty',color=orange,ha='center',weight='bold')
    a.set(xlim=(-.2,.31),ylim=(-.26,.43),xlabel='Primary residual (mag)',ylabel='Secondary residual (mag)')
    a.set_title('Ks − W3 for 390 physical pairs',loc='left',pad=10)
    a.legend(frameon=True,framealpha=1,facecolor='white',edgecolor='none',loc='lower right',fontsize=9)
    a=ax[0,1]
    a.set_title('Same 97 colour twins across bands',loc='left',pad=10)
    a.axvline(0,c='#A6B7C1',lw=1)
    keys=['dG','delta_GK','delta_JK','delta_KW3','delta_W23']
    for i,k in enumerate(keys):
        x=c[k]['rho']
        lo,hi=c[k]['bootstrap_95']
        col=blue if i<3 else green
        a.plot([lo,hi],[i,i],lw=3,color=col)
        a.scatter(x,i,s=56,edgecolor='white',color=col,zorder=3)
        a.text(x,i-.235,f'{x:.2f}',ha='center',va='bottom',fontsize=9)
    a.set(yticks=np.arange(5),yticklabels=['Absolute G','G − Ks','J − Ks','Ks − W3','W2 − W3'],
          xlim=(-.18,1.02),ylim=(4.5,-.87),xlabel='Spearman correlation with 95% bootstrap interval')
    rng=np.random.default_rng(1286)
    for a,(sid,name) in zip(ax[1],[(6447718467987494784,'TYC 8784-1182-1'),(6790307118467895040,'HD 202410 companion')]):
        v=b[b.id==sid]
        a.set_title(name,loc='left',pad=10)
        a.axvline(0,c='#A6B7C1',lw=1)
        for i,k in enumerate(['centered','displaced','target']):
            pts=v.loc[v.kind==k,'neighbor']
            a.scatter(pts,i+rng.uniform(-.17,.17,len(pts))*(i!=2),s=23 if i<2 else 85,
                      c=[blue,green,orange][i],alpha=.73 if i<2 else 1,marker='o' if i<2 else 'D',lw=0)
            if i==2:
                a.text(pts.iloc[0]+.026,i,f'{pts.iloc[0]:.1%}',va='center',weight='bold',color=orange)
        a.set(yticks=[0,1,2],yticklabels=['Single source','Injected blend','Observed field'],
              ylim=(2.6,-.65),xlim=(-.27,.60),xlabel='Fitted neighbour flux / catalogue W3 flux')
        a.xaxis.set_major_formatter(PercentFormatter(1,0))
    fig.text(.056,.028,'Each control row uses 30 matched stars. In the blend test, the nearest extra optical source receives the entire apparent excess.',
             fontsize=10)
    fig.savefig(ROOT/'wide_pairs.png',dpi=165,facecolor='white')
    plt.close(fig)

if __name__=='__main__':
    run()
