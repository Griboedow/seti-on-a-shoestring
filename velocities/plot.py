"""Diagnostic figure from the published optical and simulated velocity tables."""
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd

ROOT=Path(__file__).resolve().parent
BLUE='#12689b'
ORANGE='#c24d20'
GREEN='#15816e'
GREY='#5d6172'
INK='#1d3043'
plt.rcParams.update({'font.family':'DejaVu Sans','axes.labelcolor':INK,
                     'axes.spines.top':False,'axes.spines.right':False,
                     'axes.edgecolor':'#c6cfd8','axes.linewidth':.8,'xtick.color':INK,
                     'ytick.color':INK,'font.size':10,'text.color':INK,
                     'axes.titleweight':'bold','axes.titlecolor':INK,
                     'axes.titlepad':12,'legend.frameon':False})


def main():
    fig,ax=plt.subplots(2,2,figsize=(12,8.35))
    fig.subplots_adjust(left=.085,right=.974,bottom=.115,top=.825,hspace=.48,wspace=.265)
    fig.text(.085,.948,'HD 219134   /   Predicting a moving carrier',fontsize=20,weight='bold')
    fig.text(.085,.907,'A test of orbital precision at 1,420.40575 MHz across eight visits to Green Bank, August 2016 to February 2017.',fontsize=11,color=GREY)
    for a in ax.ravel():
        a.set_axisbelow(True)
        a.grid(axis='y',color='#e5ebf1',lw=.8)
        a.tick_params(length=3)
    a=ax[0,0]
    h=pd.read_csv(ROOT/'holdout.csv')
    a.set_title('A    Stellar velocities withheld from the fit',loc='left')
    for inst,color,marker in [('HIRES-post',BLUE,'s'),('Levy',GREEN,'o')]:
        u=h[h.instrument==inst]
        a.errorbar(u.pred_full_m_s,u.observed_m_s,yerr=u.error_m_s,fmt=marker,
                   linewidth=.85,ms=4,color=color,alpha=.84,label=inst)
    a.plot([-14,15],[-14,15],color=GREY,lw=1,ls='--')
    a.set_xlim(-13,15);a.set_ylim(-14,17)
    a.set_xlabel('Forecast with instrument terms (m/s)')
    a.set_ylabel('Measured velocity (m/s)')
    a.legend(loc='upper left',fontsize=9)
    a.text(.97,.05,'51 spectra   ·   RMS 2.38 m/s',ha='right',transform=a.transAxes,fontsize=9)
    a=ax[0,1]
    a.set_title('B    Predicted radio drift in the first ON scan',loc='left')
    d=pd.read_csv(ROOT/'uncertainties.csv')
    v=d.query("interval=='scan' and uncertainty=='nominal'")
    a.axhline(0,color=GREY,lw=.9)
    for body,color,shift in [('b',BLUE,-.08),('c',ORANGE,.08)]:
        u=v[v.body==body]
        a.errorbar(u.visit+1+shift,u.shift_Hz/u.baseline_s,
                   yerr=np.stack([-u.p16_Hz,u.p84_Hz])/u.baseline_s.to_numpy(),
                   color=color,fmt='o',ms=5,capsize=3,label='Planet '+body)
    a.set_xticks(np.arange(1,9))
    a.set_ylim(-16,21)
    a.set_ylabel('Frequency drift (Hz/s)')
    a.set_xlabel('Visit in chronological order')
    a.legend(ncol=2,loc='upper center',fontsize=9)
    a=ax[1,0]
    a.set_title('C    Uncertainty in the predicted frequency change',loc='left')
    a.set_yscale('log')
    labels=['integration','scan','on_1_to_on_3','from_first']
    x=np.arange(len(labels))
    for k,color,title in [('b',BLUE,'Planet b'),('c',ORANGE,'Planet c'),('star',GREEN,'Star')]:
        u=d[(d.uncertainty=='nominal')&(d.body==k)]
        y=u.groupby('interval').sigma68_Hz.median().reindex(labels)
        a.plot(x,y,'o-',lw=1.8,color=color,label=title,ms=5)
    a.axhline(2.79396772,color=GREY,lw=1,ls='--')
    a.text(3,3.8,'One channel',color=GREY,ha='right',va='bottom',fontsize=8.5)
    a.set_xticks(x,['18.25 s','292 s','ON 1 to 3','Across visits'])
    a.set_ylabel('Median 68% half-width (Hz)')
    a.set_ylim(8e-5,3e5);a.set_xlim(-.15,3.15)
    a.legend(ncol=3,loc='upper left',fontsize=9,handletextpad=.45,columnspacing=1.2)
    a=ax[1,1]
    a.set_title('D    Loss from using one nominal orbit',loc='left')
    w=pd.read_csv(ROOT/'overlap.csv')
    f=w[w['index']==-1]
    order=['one_scan','one_visit','all_visits']
    x=np.arange(3)
    for body,case,color,dx,title in [('b','nominal',BLUE,-.245,'b, circular'),
                                     ('b','free_b',GREY,0,'b, free eccentricity'),
                                     ('c','nominal',ORANGE,.245,'c')]:
        u=f[(f.body==body)&(f.scenario==case)].set_index('group').loc[order]
        a.bar(x+dx,u.overlap_median,width=.21,color=color,label=title)
        a.errorbar(x+dx,u.overlap_median,yerr=np.stack([u.overlap_median-u.overlap_p16,u.overlap_p84-u.overlap_median]),
                   color=INK,fmt='none',lw=1,capsize=2)
    a.set_xticks(x,['One scan','One visit','All visits'])
    a.set_ylabel('Fraction of swept-template S/N')
    a.set_ylim(0,1.25)
    a.legend(ncol=3,loc='upper center',fontsize=8.7,handletextpad=.45,columnspacing=1.2)
    fig.text(.085,.036,'B–D use simulated orbit errors. D optimizes one frequency per group in white noise and excludes the initial loss to integration smearing.',fontsize=9,color=GREY)
    fig.savefig(ROOT/'precision.png',dpi=180,facecolor='white')
    plt.close(fig)


if __name__=='__main__':
    main()
