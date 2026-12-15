"""Visual summary of the orbital search and the direction test."""
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import PercentFormatter
import numpy as np
import pandas as pd
ROOT=Path(__file__).resolve().parent
BLUE='#195caa'
ORANGE='#c44813'
TEAL='#04776b'
INK='#162d43'
GRAY='#536779'
plt.rcParams.update({'font.family':'DejaVu Sans','axes.spines.top':False,'axes.spines.right':False,
                     'axes.labelcolor':INK,'text.color':INK,'xtick.color':GRAY,'ytick.color':GRAY,
                     'axes.edgecolor':'#c3d0db','axes.titlepad':14,'axes.titleweight':'bold',
                     'font.size':10.1,'legend.frameon':False})


def draw():
    ex=pd.read_csv(ROOT/'examples.csv').query('visit==19').sort_values('elapsed_s')
    orbit=pd.read_csv(ROOT/'selection.csv').query('accepted')
    inj=pd.read_csv(ROOT/'injections.csv').query("case=='quantized'")
    fig,ax=plt.subplots(2,2,figsize=(13.6,9.25),dpi=155)
    fig.subplots_adjust(left=.155,right=.978,bottom=.115,top=.845,wspace=.265,hspace=.51)
    fig.text(.048,.945,'The same radio track appears far from HD 260655 c',fontsize=20.0,fontweight='bold')
    fig.text(.048,.903,'A line fits one trial orbit and persists when the telescope points 3.9° to 4.5° away. A navigation frequency ratio predicts its companions.',
             color=GRAY,fontsize=11.6)
    a,b,c,d=ax.ravel()
    for box in ax.ravel():
        box.grid(axis='y',color='#dee6ed',lw=.8)
        box.set_axisbelow(True)
        box.tick_params(length=3,pad=4)
    a.set_title('A    One of 928 apparent matches at HD 260655 c',loc='left')
    t=ex.elapsed_s.values
    f=ex.start_Hz.values
    pred=ex.pred_Hz.values
    ts=np.linspace(0,t.max(),200)
    qc=np.polyfit(t[::2],f[::2]-f[0],2)
    a.plot(ts/60,np.polyval(qc,ts),color=GRAY,lw=1.5)
    a.plot(ts/60,ts*orbit.loc[19,'rest_drift']*(f[0]/1.5e9),'--',color=GRAY,lw=1.3,label='Expected for the star')
    for role,col,marker,text in [('ON',BLUE,'o','Target'),('OFF',ORANGE,'D','Other directions')]:
        k=ex.role.values==role
        a.scatter(t[k]/60,f[k]-f[0],color=col,s=54,marker=marker,zorder=4,edgecolor='white',label=text)
    a.set(xlim=(-1.5,31),ylim=(-870,50),xlabel='Minutes from the first scan',ylabel='Change from 1,575,422,165 Hz (Hz)')
    a.legend(loc='lower left',fontsize=9)
    b.set_title('B    Testing a common frequency scale',loc='left')
    b.axhspan(-CHANNEL,CHANNEL,facecolor='#e9eef4')
    b.axhline(0,color=GRAY,lw=1)
    for n,color,marker,xoff in [(114,TEAL,'s',-.55),(115,BLUE,'o',0.),(116,ORANGE,'D',.55)]:
        b.scatter(t/60+xoff,ex[f'err_{n}_Hz'],color=color,marker=marker,edgecolor='white',s=49,
                  label=f'{n}/154'+('  (L5)' if n==115 else ''),zorder=4)
    b.set_xticks(t/60,ex.role.values)
    b.set(xlim=(-2.2,32),ylim=(-5.,5.),ylabel='Measured minus predicted (Hz)',xlabel='Successive telescope pointings')
    b.legend(loc='upper center',ncol=3,fontsize=9,columnspacing=1.1,handletextpad=.2)
    c.set_title('C    Selected visits at a reference 1.5 GHz',loc='left')
    y=np.arange(len(orbit))
    c.axvspan(-2,2,facecolor='#e8f4f3')
    c.axvline(0,color=GRAY,lw=.8,ls=':')
    c.errorbar(orbit.d50,y,xerr=[orbit.d50-orbit.d16,orbit.d84-orbit.d50],
               fmt='o',ms=5.3,capsize=2,color=BLUE,lw=1.7)
    c.scatter(orbit.rest_drift,y,color=ORANGE,marker='|',s=72,lw=2.)
    labels=[f'{p}   /   {m:.0f}' for p,m in zip(orbit.planet,np.floor(orbit.mjd))]
    c.set_yticks(y,labels,fontsize=9)
    c.set(xlim=(-2.6,2.6),ylim=(6.55,-.55),xlabel='Predicted frequency drift (Hz/s)')
    d.set_title('D    A weak line can fade within each spectrum',loc='left')
    x=np.arange(4)
    v=100*np.array([inj[f'optimistic_above20_at_{sn}'].sum() for sn in [25,50,100,200]])/inj.true_in_support.sum()
    d.bar(x,v,width=.58,color=TEAL)
    for i,val in enumerate(v):
        d.text(i,val+2.6,f'{val:.1f}%',ha='center',color=INK,fontsize=10.4,fontweight='bold')
    d.set(ylabel='Fraction above threshold',xlabel='S/N before frequency smearing',ylim=(0,82))
    d.set_xticks(x,['25','50','100','200'])
    d.yaxis.set_major_formatter(PercentFormatter(100))
    fig.text(.05,.037,'B uses the observed L1 line in each pointing. Shading spans one channel either way. C labels give planet and MJD. Orange ticks show host rest.',fontsize=9.4,color=GRAY)
    fig.text(.05,.014,'C shows the 16th–84th percentile range and the nominal ±2 Hz/s search. D is an optimistic one-channel model for 24,030 in-range injections.',fontsize=9.4,color=GRAY)
    fig.savefig(ROOT/'carriers.png',facecolor='white',bbox_inches='tight',pad_inches=.24)


CHANNEL=2.7939677238464355
if __name__=='__main__':
    draw()
