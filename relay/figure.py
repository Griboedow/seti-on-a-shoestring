"""Visualize frozen early selections and the same directions in held-out quarters."""
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
ROOT=Path(__file__).resolve().parent
BLUE='#186a87'
GOLD='#b65519'
INK='#19334a'
GRAY='#8396a6'

def draw():
    d=pd.read_csv(ROOT/'checked.csv')
    g=pd.read_csv(ROOT/'channels.csv').query("field=='SAP_FLUX'").set_index('kic').loc[d.kic]
    assert len(d)==10 and d.eligible.all() and not d.passes.any()
    fig,(ax,bx)=plt.subplots(1,2,figsize=(11,5.1),gridspec_kw={'width_ratios':[1.05,1]},sharey=True)
    y=np.arange(len(d))
    ax.hlines(y,d.early_z,d.z,color='#c5d3db',lw=2)
    ax.axvline(0,color='#9aadb8',lw=1,ls='--')
    ax.scatter(d.early_z,y,s=45,color=GOLD,label='Q0–8 selection',zorder=3)
    ax.scatter(d.z,y,s=45,color=BLUE,label='Q9–17 test',zorder=3)
    ax.set_yticks(y,[f"{s} → {r.split()[-1]}" for s,r in zip(d.source,d.receiver)])
    ax.set(xlim=(-2.3,4),ylim=(9.55,-.67),xlabel='Contrast in units of rotation scatter')
    ax.legend(loc='lower left',bbox_to_anchor=(0,1.012),ncols=2,frameon=False,borderaxespad=0,fontsize=9)
    bx.set_xscale('log')
    bx.axvspan(.001,.005,color='#d1ece5')
    bx.axvline(.005,color='#007867',lw=1)
    bx.hlines(y,d['rank'],g['rank'],color='#c5d3db',lw=1.5)
    bx.scatter(d['rank'],y,color=BLUE,s=45,label='Corrected flux')
    bx.scatter(g['rank'],y,facecolor='white',s=30,edgecolor=INK,marker='D',label='Aperture flux')
    bx.set(xlim=(.001,1.25),xlabel='Later upper rank fraction   ·   smaller is stronger')
    bx.text(.0022,4.5,'Required ≤ 0.005',color='#007867',rotation=90,ha='center',va='center',fontsize=10)
    bx.legend(loc='lower left',bbox_to_anchor=(0,1.012),ncols=2,frameon=False,borderaxespad=0,fontsize=9)
    for a in ax,bx:
        a.spines[['left','right','top']].set_visible(False)
        a.tick_params(axis='y',length=0,pad=8,colors=INK)
        a.grid(axis='y',color='#e5ebef',linewidth=.65)
        a.set_axisbelow(True)
    fig.subplots_adjust(left=.18,right=.975,bottom=.15,top=.76,wspace=.10)
    fig.text(.028,.924,'Kepler    /    None of the ten alignment predictions repeated strongly enough',fontsize=16,color=INK,weight='bold')
    fig.text(.029,.865,'The two planets had to line up off the stellar disk. Three control times removed light tied to either orbit alone.',color=INK,fontsize=10)
    fig.savefig(ROOT/'forecasts.png',dpi=180)

if __name__=='__main__':draw()
