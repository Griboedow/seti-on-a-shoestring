"""Draw the LHS 1817 stability and photometric diagnostics."""
import json
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import FixedLocator, PercentFormatter
from pathlib import Path

ROOT = Path(__file__).resolve().parent
BLUE,TEAL,ORANGE,PURPLE,INK,GRAY='#1759a6','#087c72','#c34f22','#865087','#182e42','#50647a'
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10.4,'axes.spines.right':False,
                     'axes.spines.top':False,'axes.labelcolor':INK,'text.color':INK,
                     'xtick.color':GRAY,'ytick.color':GRAY,'axes.edgecolor':'#c6d3db',
                     'legend.frameon':False,'axes.titleweight':'bold','axes.titlepad':13})


def draw():
    x=json.loads((ROOT/'summary.json').read_text())
    dyn=pd.read_csv(ROOT/'dynamics.csv')
    curves=pd.read_csv(ROOT/'curves.csv')
    spectra=pd.read_csv(ROOT/'spectra.csv')
    fig,axes=plt.subplots(2,2,figsize=(13.5,9.3),dpi=155,layout=None)
    fig.subplots_adjust(left=.085,right=.973,top=.845,bottom=.105,wspace=.31,hspace=.48)
    fig.text(.064,.946,'LHS 1817    /    A passive dust ring fits the infrared colours',fontsize=20.6,weight='bold',ha='left')
    fig.text(.064,.907,'The binary orbit sets a dynamical scale. The infrared measurements allow a wide range of emitting radii.',
             color=GRAY,fontsize=12,ha='left')
    for ax in axes.ravel():
        ax.grid(axis='y',color='#e0e7eb',lw=.8,zorder=-2)
        ax.set_axisbelow(True)
        ax.tick_params(length=3,pad=5)
    a,b,c,d=axes.ravel()
    a.set_title('A    Test particles over 2,000 binary orbits',loc='left')
    for m,col in [(.5,PURPLE),(.64,BLUE),(1.03,ORANGE),(1.11,TEAL)]:
        u=dyn[(dyn.wd_mass==m)&(dyn.steps==128)]
        a.plot(u.radius_over_binary,u.survive_2000/u.n,'-',lw=1.9,color=col,label=fr'{m:.2f} M$_\odot$')
    a.axvspan(2.222,2.276,color=GRAY,alpha=.12)
    a.set(xlim=(1.87,2.47),ylim=(-.03,1.05),xlabel='Starting radius / binary semimajor axis',ylabel='Surviving launch phases')
    a.yaxis.set_major_formatter(PercentFormatter(1))
    a.legend(title='WD mass',ncol=1,loc='center right',fontsize=9.0,handlelength=1.5)
    b.set_title('B    Radius inferred from colours',loc='left')
    b.axvspan(.55,1,color='#f4e7e0')
    b.axvline(1,color=INK,lw=1,ls=':')
    for name,key,col,ls,label in [('grey','logL_W34',GRAY,'--','Grey, W3 and W4'),
                  ('grey','logL_all',BLUE,'-','Grey, W2 to W4'),
                  ('knee10','logL_all',TEAL,'-','10 µm break, β = 1'),
                  ('knee2','logL_all',ORANGE,'-','2 µm break, β = 1')]:
        u=curves[curves.name==name]
        b.plot(u.q,np.exp(u[key]-u[key].max()),ls,lw=2,color=col,label=label)
    b.set(xscale='log',xlim=(.55,18),ylim=(-.028,1.05),xlabel='Emission radius / stability limit',ylabel='Likelihood / own maximum')
    b.set_xticks([.6,1,2,3,5,10,15],['0.6','1','2','3','5','10','15'])
    b.xaxis.set_minor_locator(FixedLocator([]))
    b.legend(fontsize=8.5,loc='upper right',ncol=1,labelspacing=.25,handlelength=1.4,
             facecolor='white',frameon=True,framealpha=.91,edgecolor='none')
    c.set_title('C    W3 sets the emitting area',loc='left')
    names=['grey','grey_1.5','grey_2','WD','M_star']
    c.axvline(0,color=INK,lw=1.1,ls=':')
    for band,col,offset in [('W2',BLUE,.13),('W4',ORANGE,-.13)]:
        z=np.array([x['W3_predictions'][name]['delta_'+band] for name in names])
        c.errorbar(z[:,1],np.arange(len(names))+offset,xerr=[z[:,1]-z[:,0],z[:,2]-z[:,1]],
                  color=col,fmt='o',ms=5.1,lw=1.8,capsize=2,label=band)
    c.set_yticks(range(5),['At limit','1.5 × limit','2 × limit','Around WD','Around M star'])
    c.set(xlim=(-.30,.335),ylim=(4.6,-.6),xlabel='Predicted minus observed magnitude')
    c.legend(loc='upper right',ncol=2,fontsize=9)
    d.set_title('D    A short-wavelength test of the geometry',loc='left')
    for name,col,ls,label in [('grey',BLUE,'-','Grey at limit'),('outer_grey',TEAL,'-','Grey at 2 × limit'),
                               ('WD',PURPLE,'--','Around WD'),('knee2',ORANGE,':','2 µm break at 3.55 × limit')]:
        v=spectra[spectra.model==name]
        d.plot(v.micron,v.excess_mJy_p50,ls,lw=2.2,color=col,label=label)
    d.set(xscale='log',xlim=(3.4,36),ylim=(0,13.3),xlabel='Wavelength (µm)',ylabel='Excess flux density (mJy)')
    d.set_xticks([3.5,5,7,10,15,20,30],['3.5','5','7','10','15','20','30'])
    d.xaxis.set_minor_locator(FixedLocator([]))
    d.legend(fontsize=8.2,loc='upper right',handlelength=1.5)
    fig.text(.064,.025,'Shading marks the range of numerical limits in A and the region inside the adopted limit in B. Bars in C span the 16th to 84th percentiles.',
             fontsize=9.6,color=GRAY)
    fig.savefig(ROOT/'ring.png',facecolor='white',bbox_inches='tight',pad_inches=.24)


if __name__=='__main__':
    draw()
