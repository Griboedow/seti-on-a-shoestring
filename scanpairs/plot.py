"""Show the original anomaly beside the independent forty-pair transfer test."""
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ROOT=Path(__file__).resolve().parent
t=pd.read_csv(ROOT.parent/'gaiapair'/'geometry.csv').query("star=='B'").dropna(subset=['angle'])
c=pd.read_csv(ROOT/'comparisons.csv').query('eligible').sort_values('deviation_ratio')
h=pd.read_csv(ROOT/'hd139139.csv').iloc[0]
blue,teal,amber,ink='#2e578a','#087e80','#b34a22','#142d45'
plt.rcParams.update({'font.size':10,'text.color':ink,'axes.labelcolor':ink,'axes.spines.top':False,
                     'axes.spines.right':False,'axes.edgecolor':'#9baec0','xtick.color':ink,'ytick.color':ink,
                     'figure.facecolor':'white','savefig.facecolor':'white'})
fig,(a,b)=plt.subplots(1,2,figsize=(11.8,4.95),gridspec_kw={'width_ratios':[1.15,1]})
fig.subplots_adjust(left=.077,right=.976,bottom=.22,top=.76,wspace=.27)
fig.text(.032,.93,'The largest brightness changes follow Gaia’s viewing geometry',size=16.5,weight='bold')
fig.text(.033,.86,'The stars stay several arcseconds apart on the sky. Their projected spacing along the scan changes.',size=11)
a.set_title('HD 139139 B    /    63 resolved visits',loc='left',size=11.5,weight='bold',pad=11)
a.axvspan(0,.5,color='#fbede7')
a.axvspan(1,3.55,color='#eaf3f8')
a.axhline(0,color='#9baec0',lw=.8)
for flag,color in [(False,blue),(True,amber)]:
    z=t[(t.faint|t.bright)==flag]
    a.errorbar(z.along_arcsec.abs(),-z.deficit_ppm/1e4,yerr=z.unc_ppm/1e4,fmt='o',ms=5 if flag else 4,
               mfc=color,mec='white',mew=.35,ecolor=color,lw=1,alpha=.96 if flag else .77,zorder=3)
a.set(xlim=(0,3.45),ylim=(-3.9,3.85),ylabel='Change from median G flux (%)',xlabel='Absolute separation along the scan (arcsec)')
a.text(.23,3.24,'Near',ha='center',color=amber,weight='bold')
a.text(2.2,3.24,'Far',ha='center',color=blue,weight='bold')
a.text(1.11,-3.47,'All 5 flagged visits fall in the near region',fontsize=9.4,color=amber)
b.set_title('Independent check    /    30 eligible pairs',loc='left',size=11.5,weight='bold',pad=11)
b.axvspan(.70,1,color='#f2f4f6')
b.axvline(1,lw=1,ls='--',color=ink,zorder=0)
b.set_xscale('log')
rng=np.random.default_rng(42)
for i,(k,color,label) in enumerate([('deviation_ratio',teal,'Absolute flux deviation'),('unc_ratio',blue,'Reported error')]):
    y=1-i
    vals=c[k].to_numpy()
    b.scatter(vals,y+rng.uniform(-.135,.135,len(c)),c=color,s=32,alpha=.78,edgecolors='white',lw=.5)
    b.scatter(h[k],y-.24,marker='D',color=amber,s=46,zorder=4)
    b.text(.84,y+.31,label,weight='bold')
    b.text(24,y+.31,f'Median {np.median(vals):.2f}×',ha='right',color=color)
    b.text(h[k]*1.12,y-.265,f'{h[k]:.2f}×',color=amber,va='center',fontsize=9)
b.set(xlim=(.76,25),ylim=(-.49,1.58),yticks=[],xlabel='Near / far ratio for each fainter star')
b.set_xticks([1,2,3,5,10,20],['1','2','3','5','10','20'])
b.spines['left'].set_visible(False)
fig.text(.033,.054,'Diamonds show HD 139139 B. Each comparison star contributes one ratio per measure. Ten pairs lacked enough visit groups.',fontsize=9.6)
fig.savefig(ROOT/'geometry.png',dpi=180)
