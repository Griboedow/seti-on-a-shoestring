"""Show both optical series and the independent response they predict."""
import matplotlib.pyplot as plt
import numpy as np
from measure import ROOT, pd

dark, gray, blue, orange = '#192f46','#506882','#077770','#bf4813'
plt.rcParams.update({'text.color':dark, 'axes.labelcolor':dark, 'xtick.color':gray,
                     'ytick.color':gray, 'font.size':10, 'axes.spines.top':False,
                     'axes.spines.right':False, 'axes.edgecolor':'#becbd3'})
fig,(ax,ir) = plt.subplots(1,2,figsize=(11,4.6))
fig.subplots_adjust(left=.085,right=.96,top=.765,bottom=.18,wspace=.35)
fig.text(.032,.909,'C40 faded without the predicted infrared brightening',
         weight='bold',fontsize=17)
x = pd.read_csv(ROOT/'blocks.csv').set_index('field').loc['C40']
d = pd.read_csv(ROOT/'test.csv').set_index('field').loc['C40']
a = pd.read_csv(ROOT/'annual.csv')
for band, c in zip('gr',[blue,orange]):
    t = a[a.band == band]
    ax.plot(t.year,100*(1-10**(-.4*(t['median']-x[band+'0']))),'o-',lw=2,c=c,
            label='ZTF '+band)
ax.invert_yaxis()
ax.set_xticks(range(2019,2025))
ax.set(ylabel='Flux loss from 2019–20 (%)',xlabel='Year')
ax.grid(axis='y',alpha=.16)
ax.legend(frameon=False, loc='upper right',ncol=2)
ax.set_title('Annual optical medians',loc='left',pad=10,fontsize=12,weight='bold')
for i,col in enumerate(('w1','w2')):
    result = d[col]
    gain = d[f'pred{i+1}_800']
    delta = abs(gain)*np.hypot(.2,d.r_error/d.r)
    ir.plot([i,i],[result,gain],c='#bcc9d0',lw=2,zorder=1)
    ir.errorbar(i,gain,yerr=delta,fmt='D',ms=7,c=orange,capsize=4,
                label='800 K prediction' if i==0 else None)
    ir.errorbar(i,result,yerr=d[col+'_error'],fmt='o',ms=8,c=blue,capsize=4,
                label='NEOWISE' if i==0 else None)
    for y,c in ((result,blue),(gain,orange)):
        ir.text(i+.09,y if y>0 else y-.048,f'{y:+.3f}',va='center',color=c,weight='bold')
ir.axhline(0,c=gray,lw=.8,ls='--',zorder=0)
ir.set(ylim=(-.24,1.56),xlim=(-.37,1.56),ylabel='Change in flux density (mJy)')
ir.set_xticks([0,1],['W1   3.4 µm','W2   4.6 µm'])
ir.legend(frameon=False,loc='upper left',ncol=2,fontsize=9)
ir.set_title('Change between endpoint blocks',loc='left',pad=10,fontsize=12,weight='bold')
fig.savefig(ROOT/'balance.png',dpi=155)
