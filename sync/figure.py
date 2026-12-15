"""Figures for the two-clock test, including the spatial failure mode."""
from pathlib import Path
import json
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import NullFormatter
from metadata import ROOT,CACHE

INK='#192f42'
GRAY='#566b79'
BLUE='#11669a'
TEAL='#008776'
RED='#bb4b2c'
YELLOW='#edcc89'
plt.rcParams.update({'font.family':'DejaVu Sans','axes.labelcolor':INK,
                     'axes.spines.top':False,'axes.spines.right':False,
                     'axes.edgecolor':'#c4d2da','axes.linewidth':.8,'xtick.color':INK,
                     'ytick.color':INK,'font.size':10,'text.color':INK,
                     'axes.titleweight':'bold','axes.titlecolor':INK,
                     'axes.titlepad':11,'legend.frameon':False})


def decorate(ax):
    ax.set_axisbelow(True)
    ax.grid(axis='y',color='#e5ebf1',lw=.8)
    ax.tick_params(length=3)


def header(fig,title,subtitle):
    fig.text(.076,.947,title,fontsize=19,weight='bold')
    fig.text(.076,.905,subtitle,fontsize=10.6,color=GRAY)


def summary():
    fig,ax=plt.subplots(2,2,figsize=(12.7,8.4))
    fig.subplots_adjust(left=.115,right=.972,bottom=.115,top=.835,hspace=.46,wspace=.29)
    header(fig,'Can distant bursts predict flashes from nearby stars?',
           'Two independent timing tests with 625 usable primary light curves and 48 nominated follow-up visits to 31 systems.')
    for a in ax.ravel():decorate(a)
    a=ax[0,0]
    v=np.load(CACHE/'primary_null.npy')
    stat=json.loads((ROOT/'discovery_test.json').read_text())['primary']
    a.set_title('A    Timing against the first burst',loc='left')
    a.hist(v,bins=55,color='#8ab8d2',edgecolor='white',linewidth=.2)
    a.axvline(stat['observed'],lw=2.3,color=RED)
    a.text(.035,.91,'Observed 60.47',color=RED,transform=a.transAxes,weight='bold')
    a.text(.035,.825,'One-sided p = 0.606',color=INK,transform=a.transAxes)
    a.text(.965,.92,'99,999 shuffles',color=BLUE,ha='right',transform=a.transAxes)
    a.set_xlabel('Sum of timing weights')
    a.set_ylabel('Within-sector shuffles')
    a.set_ylim(0,1.08*a.get_ylim()[1])
    a=ax[0,1]
    a.set_title('B    Timing precision for an unrelated burst',loc='left')
    x=pd.read_csv(ROOT/'pair_rank.csv')
    a.set_xscale('log');a.set_yscale('log')
    lo,hi=2.,155.
    guide=np.geomspace(lo,hi,50)
    for k in (10,100):
        a.plot(guide,guide/k,'--',lw=1,color='#9aabb7',zorder=1)
    high=x.A_pos_score>=8
    for use,color,name in [(~high,BLUE,'Weaker first peak'),(high,RED,'First score ≥ 8')]:
        a.scatter(x.sigma_d[use]*24,x.pred_sigma_d[use]*24,color=color,s=32,edgecolor='white',lw=.55,label=name,zorder=4)
    a.set_xlim(lo,hi);a.set_ylim(.13,8.8)
    a.xaxis.set_minor_formatter(NullFormatter())
    a.yaxis.set_minor_formatter(NullFormatter())
    a.set_xticks([2,5,10,20,50,100],['2','5','10','20','50','100'])
    a.set_yticks([.2,.5,1,2,5],['0.2','0.5','1','2','5'])
    a.set_xlabel('Original uncertainty (hours)')
    a.set_ylabel('Conditional uncertainty (hours)')
    a.legend(loc='upper left',fontsize=8.7,handletextpad=.2)
    a.text(.98,.04,'Median 60.0 h → 1.39 h',color=GRAY,ha='right',transform=a.transAxes,fontsize=9)
    a=ax[1,0]
    a.set_title('C    Follow-ups to strong first peaks',loc='left')
    q=pd.read_csv(ROOT/'window_coverage.csv')
    q=q[q.A_score>=8].sort_values(['TICID','sector']).reset_index(drop=True)
    names={289972535:'G 253-6',288634843:'LP 25-2',120506718:'LEHPM 254',367856400:'TIC 367856400'}
    labels=[names[r.TICID]+'   S'+str(r.sector) for r in q.itertuples()]
    a.grid(False)
    a.set_yticks(range(len(q)),labels,fontsize=8.6)
    a.invert_yaxis()
    a.set_xlim(0,9.3)
    a.set_xlabel('Highest pulse score inside the ±2σ window')
    a.axvline(8,color=RED,ls='--',lw=1.5)
    a.text(8.13,.3,'Cut',color=RED,fontsize=8.5)
    for j,r in enumerate(q.itertuples()):
        if r.good_centres_3==0:
            a.text(.14,j,'No usable window',fontsize=9,color=GRAY,va='center')
        else:
            a.barh(j,r.strongest_any_inside,color=TEAL,height=.6)
            a.text(r.strongest_any_inside+.12,j,f'{r.strongest_any_inside:.2f}',va='center',fontsize=9)
    a.set_ylim(len(q)-.45,-.58)
    a=ax[1,1]
    a.set_title('D    Recovery of two injected pulses',loc='left')
    q=pd.read_csv(ROOT/'recovery.csv')
    for dur,color,shape in [(6,BLUE,'o'),(10,TEAL,'s')]:
        z=q[q.width_min==dur]
        a.plot(z.amplitude,z.both_timing*100,color=color,lw=1.4,ls='--',alpha=.8)
        a.plot(z.amplitude,z.both_high*100,marker=shape,ms=5,color=color,lw=2,label=f'{dur} minutes')
    a.set_xticks([3,5,10,15,20])
    a.set_xlabel('Injected amplitude / sector noise floor')
    a.set_ylabel('Injected pairs recovered (%)')
    a.set_ylim(-2,56)
    a.legend(loc='upper left',fontsize=9)
    a.text(.96,.055,'Dashed curves omit the score cut',color=GRAY,ha='right',transform=a.transAxes,fontsize=9)
    fig.text(.076,.031,'The nearest second-sector maximum missed its prediction by 3.07σ. No primary and follow-up pair met both timing and pulse-score criteria.',fontsize=9.4,color=GRAY)
    fig.savefig(ROOT/'synchrony.png',dpi=180,facecolor='white')
    plt.close(fig)


def followup():
    fig,ax=plt.subplots(2,3,figsize=(13.25,8.3),gridspec_kw={'height_ratios':[.9,1.05]})
    fig.subplots_adjust(left=.076,right=.973,bottom=.125,top=.812,hspace=.48,wspace=.27)
    header(fig,'Stellar flares and telescope motion leave different traces',
           'The high-scoring events brighten the star image. In both visits of the best timing pair, light moves across the detector.')
    short=pd.read_csv(ROOT/'fast_profiles.csv')
    slow=pd.read_csv(ROOT/'local_profiles.csv')
    legend=[Line2D([],[],marker='o',ms=4,color=BLUE,lw=0,label='TESS measurements'),
            Line2D([],[],color=TEAL,lw=2,label='Flare fit'),Line2D([],[],color=RED,lw=1.4,ls='--',label='Rectangular fit')]
    fig.legend(handles=legend,loc='upper center',bbox_to_anchor=(.50,.894),ncol=3,fontsize=9.2)
    for i,(tic,title,tab) in enumerate([(288634843,'LP 25-2  ·  120 s',slow),(120506718,'LEHPM 254  ·  120 s',slow),
                                         (289972535,'G 253-6  ·  20 s',short)]):
        a=ax[0,i];decorate(a)
        a.set_title(title,loc='left')
        z=tab[tab.TICID==tic]
        base=np.median(z.flux_noise_units[abs(z.minutes)>20])
        a.scatter(z.minutes,z.flux_noise_units-base,color=BLUE,edgecolor='white',s=23 if i<2 else 13,
                  lw=.4,alpha=.95 if i<2 else .8,zorder=4)
        a.plot(z.minutes,z.flare-base,color=TEAL,lw=2.5)
        a.plot(z.minutes,z.box-base,'--',color=RED,lw=1.6)
        a.set_xlim(-19,25)
        a.set_xlabel('Minutes from selected centre')
        if i==0:a.set_ylabel('Flux change / noise floor')
    images=pd.read_csv(ROOT/'pixel_differences.csv')
    point=pd.read_csv(ROOT/'pointing.csv')
    for i,(tic,sector,title) in enumerate([(288634843,21,'LP 25-2  ·  S21'),(142591776,60,'HD 97584  ·  S60'),(142591776,75,'HD 97584  ·  S75')]):
        a=ax[1,i]
        a.set_title(title,loc='left')
        q=images[(images.TICID==tic)&(images.sector==sector)]
        z=q.pivot(index='y',columns='x',values='delta').to_numpy()
        aperture=q.pivot(index='y',columns='x',values='aperture').to_numpy()
        peak=np.nanmax(abs(z))
        a.imshow(z,cmap='RdBu_r',vmin=-peak,vmax=peak,origin='lower',interpolation='nearest')
        a.contour(aperture.astype(float),levels=[.5],colors=[INK],linewidths=.85,alpha=.9)
        a.set_xticks([]);a.set_yticks([])
        row=point[(point.TICID==tic)&(point.sector==sector)].iloc[0]
        if i:
            v=[row.neighbor_dx,row.neighbor_dy]
            x,y=np.array(v)/np.linalg.norm(v)*2.
            a.annotate('',xy=(1.95+x,2.1+y),xytext=(1.95,2.1),arrowprops=dict(arrowstyle='-|>',lw=2.,color=INK))
            text=f'Image motion explains {row.shift_fraction_explained:.1%}'
        else:text=f'Brightening explains {row.flux_fraction_explained:.1%}'
        a.text(.5,-.09,text,ha='center',transform=a.transAxes,fontsize=9.3,color=GRAY)
    fig.text(.076,.035,'Red and blue show positive and negative pixel changes on separate symmetric scales. The outline marks the aperture. Arrows show motion measured in neighbours.',fontsize=9,color=GRAY)
    fig.savefig(ROOT/'followup.png',dpi=180,facecolor='white')
    plt.close(fig)


if __name__=='__main__':
    summary()
    followup()
