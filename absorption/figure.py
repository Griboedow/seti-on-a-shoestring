"""Reproduce the two figures from the public derived tables."""
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from sampling import ROOT,d6_data,control

INK,SLATE,TEAL,ORANGE,BLUE,GREY = '#192c3b','#516776','#007c79','#cb4d26','#315f9c','#96a5b0'
plt.rcParams.update({'font.size':10.2,'axes.spines.right':False,'axes.spines.top':False,
                    'axes.labelcolor':INK,'xtick.color':SLATE,'ytick.color':SLATE,'text.color':INK,
                    'axes.edgecolor':'#cbd7df','axes.titleweight':'bold','axes.titlepad':11,
                    'legend.fontsize':9.2,'legend.frameon':False,'axes.grid':False})


def pair():
    f,(a,b) = plt.subplots(1,2,figsize=(12,4.7))
    f.subplots_adjust(left=.075,bottom=.22,right=.98,top=.89,wspace=.27)
    for ax in (a,b):
        ax.set_axisbelow(True)
        ax.grid(axis='y',color='#e7edf1')
    return f,a,b


def atmosphere():
    f,a,b = pair()
    star,d = d6_data()
    a.set_title('A   The rise in SPHEREx detector 6',loc='left')
    a.axvspan(4.8,4.99,color='#eef4f7')
    for rel,col,marker in [('dr1',TEAL,'o'),('qr3',BLUE,'^')]:
        r = star[star.release==rel]
        obs = r.mJy/r.reference
        z = 100*(obs/np.median(obs[r.wave<=4.8])-1)
        a.scatter(r.wave,z,s=31,c=col,marker=marker,edgecolor='white',linewidth=.5,zorder=3,
                  label=rel.upper()+'   %+.2f%%'%np.median(z[r.wave>4.8]))
        a.plot([4.802,4.978],[np.median(z[r.wave>4.8])]*2,color=col,lw=1.5)
    grid = np.linspace(4.45,4.98,200)
    curve = 1.+control.addition(grid)/control.spectrum(d,6)(grid)
    a.plot(grid,100*(curve/np.median(curve[grid<=4.8])-1),color=ORANGE,ls='--',lw=2,label='WISE grey ring')
    a.axhline(0,color=SLATE,lw=.8,alpha=.7)
    a.set(xlim=(4.44,4.99),ylim=(-5.,8.),xlabel='Wavelength (μm)',ylabel='Relative to the 20-star reference (%)')
    a.legend(loc='upper left',ncol=1)
    b.set_title('B   The two bands favour different models',loc='left')
    p = pd.read_csv(ROOT/'predictions.csv').query("release=='dr1'")
    q = p.merge(pd.read_csv(ROOT/'mearth_models.csv'),on='name')
    target = pd.read_csv(ROOT/'mearth.csv').iloc[0].d3_dr1
    r = star[star.release=='dr1']
    contrast = np.median((r.mJy/r.reference)[r.wave>4.8])/np.median((r.mJy/r.reference)[r.wave<=4.8])-1
    b.axhline(100*contrast,color=ORANGE,ls=':',lw=1.)
    b.axvline(100*target,color=ORANGE,ls=':',lw=1.)
    for family,col,marker in [('ACES',TEAL,'o'),('BT',BLUE,'s')]:
        z = q[(q.family==family)&q.temperature.between(3000,3500)&(q.logg==5)]
        b.scatter(100*z.d3_dr1,100*z.d6_synthetic,c=col,marker=marker,s=40,
                  edgecolor='white',linewidth=.5,label=family+'   3000–3500 K')
    z = q[(q.family=='BT')&(q.temperature<3000)]
    b.scatter(100*z.d3_dr1,100*z.d6_synthetic,c=SLATE,marker='D',s=30,label='BT   2600–2800 K')
    b.scatter(100*target,100*contrast,c=ORANGE,marker='*',s=220,edgecolor='white',linewidth=.7,zorder=4)
    b.annotate('LHS 1817',(100*target,100*contrast),xytext=(12,11),textcoords='offset points',color=ORANGE,
               weight='bold',fontsize=10)
    b.set(xlim=(-9.7,5.25),ylim=(-1.5,5.15),xlabel='K index at the DR1 wavelengths (%)',
          ylabel='D6 contrast in DR1 (%)')
    b.legend(loc='lower left')
    f.text(.075,.035,'A   Each release is normalized below 4.80 μm.     B   The K index uses one 2013 SpeX spectrum. '
           'D6 uses later SPHEREx data and a synthetic baseline for models.',fontsize=9,color=SLATE)
    f.savefig(ROOT/'atmosphere.png',dpi=180)
    plt.close(f)


def chemistry():
    f,a,b = pair()
    z = pd.read_csv(ROOT/'structure_stars.csv')
    q,t = z.iloc[1:],z.iloc[0]
    other = pd.read_csv(ROOT/'repeat_stars.csv').query('used')
    fit = pd.read_csv(ROOT/'sodium.csv').query("subset=='all' and proxy=='Na_A' and metric=='coefficient'").iloc[0]
    x = np.linspace(q.Na_A.min(),q.Na_A.max(),100)
    a.set_title('A   Similar stars with strong sodium lines',loc='left')
    a.plot(x,x*fit.slope+fit.intercept,color=INK,lw=1.3,ls='--',label='Fit to the first group')
    a.scatter(q.Na_A,q.coefficient,color=TEAL,s=34,edgecolor='white',linewidth=.5,zorder=3,
              label='First 40 M5V stars   ρ = 0.91')
    a.scatter(other.Na_A,other.coefficient,edgecolor=BLUE,facecolor='none',s=30,marker='s',linewidth=1,zorder=2,
              label='Next 40 M5V stars   ρ = 0.63')
    a.scatter(t.Na_A,t.coefficient,color=ORANGE,marker='*',s=210,edgecolor='white',linewidth=.5,zorder=4)
    a.annotate('LHS 1817',(t.Na_A,t.coefficient),xytext=(0,-23),ha='center',textcoords='offset points',
               color=ORANGE,weight='bold',fontsize=10)
    a.set(xlabel='Na I equivalent width at 2.2 μm (Å)',ylabel='Relative CO template coefficient',ylim=(-.37,.46))
    a.legend(loc='upper left')
    b.set_title('B   Do the absorption lines align?',loc='left')
    s = pd.read_csv(ROOT/'shift_check.csv')
    b.axvspan(-75,75,color='#e7edf1')
    b.axhline(0,color=SLATE,lw=.8)
    b.plot(s.shift_kms,s.Na_correlation,color=TEAL,lw=2,label='Change with sodium in the controls')
    b.plot(s.shift_kms,s.correlation,color=ORANGE,lw=2,label='LHS 1817 vs. controls')
    b.set(xlabel='Trial shift of the CO template (km/s)',ylabel='Correlation after removing a smooth slope',
          xlim=(-1800,1800),ylim=(-.5,.80))
    b.legend(loc='upper left')
    f.text(.075,.035,'The coefficient measures extra CO-like structure relative to other K spectra. '
           'The shaded band spans one SpeX resolution element.',fontsize=9,color=SLATE)
    f.savefig(ROOT/'chemistry.png',dpi=180)
    plt.close(f)


if __name__=='__main__':
    atmosphere()
    chemistry()
