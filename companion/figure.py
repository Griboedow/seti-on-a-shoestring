"""Spatial fit and exposure-to-exposure scatter for the HD 202410 companion."""
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from spatial import ROOT,qstar

def run():
    m=np.load(ROOT/'profile.npz')
    f=pd.read_csv(ROOT/'individual.csv').query('band==3')
    robust=pd.read_csv(ROOT/'robust.csv').query('limit==1.5')
    ink='#183649'
    blue='#1B6D94'
    rust='#C55925'
    plt.rcParams.update({'font.size':10,'axes.titleweight':'bold','axes.labelcolor':ink,
                         'text.color':ink,'axes.edgecolor':'#A6B7C1','xtick.color':ink,
                         'ytick.color':ink,'axes.spines.top':False,'axes.spines.right':False})
    fig,(a,b)=plt.subplots(1,2,figsize=(11.2,5.25),gridspec_kw={'width_ratios':[1,1.15]})
    fig.subplots_adjust(left=.08,right=.97,wspace=.31,bottom=.22,top=.75)
    fig.text(.055,.907,'HD 202410 companion across ten WISE exposures',fontsize=18,weight='bold')
    fig.text(.055,.841,'The extra 12 μm light falls near the star. The first five exposures contribute most of the excess.',fontsize=11.2)
    a.set_title('Possible positions of the extra light',loc='left',pad=10)
    im=a.contourf(m['xx'],m['yy'],m['loss'],levels=np.linspace(0,20,41),cmap='Blues_r',extend='max')
    a.plot(0,0,'+',color='white',markersize=13,mew=2.2)
    a.plot(*m['known'],'x',color=rust,markersize=9,mew=2.2)
    a.text(-.5,.65,'Star',weight='bold',color='white',ha='right')
    a.text(m['known'][0]+.5,m['known'][1]-.12,'Neighbour',color=rust,weight='bold',ha='right')
    a.set(xlim=(6,-6),ylim=(-6,6),aspect='equal',xlabel='East offset (arcsec)',ylabel='North offset (arcsec)')
    bar=fig.colorbar(im,ax=a,pad=.035,ticks=[0,5,10,15,20])
    bar.set_label('Increase in fit statistic')
    b.set_title('Flux fitted at the companion',loc='left',pad=10)
    b.axhspan(.95*qstar,1.05*qstar,color=rust,alpha=.09)
    b.axhline(qstar,c=rust,ls='--',lw=1.6,label='Expected stellar flux')
    b.errorbar(np.arange(1,11),f.star,yerr=f.err_star,fmt='o',ms=5,color=blue,
               ecolor='#82ADB9',capsize=3,zorder=3,label='Individual exposure')
    for j in [0,1]:
        b.hlines(robust.star.iloc[j+1],.6+j*5,5.4+j*5,colors=ink,lw=2.4,
                 label='Robust fit to five exposures' if j==0 else None)
    b.set(xticks=range(1,11),xlim=(.35,10.65),ylim=(.035,.152),xlabel='Exposure in time order',
          ylabel='Companion / primary W3 flux')
    b.legend(fontsize=9,frameon=False,loc='upper center',bbox_to_anchor=(.5,-.21),ncol=2,
             handlelength=1.6,columnspacing=1.1)
    fig.text(.058,.034,'Darker blue indicates a better fit. The map assumes a fixed stellar flux.',fontsize=8.5)
    fig.savefig(ROOT/'location.png',dpi=160,facecolor='white')
    plt.close(fig)

if __name__=='__main__':
    run()
