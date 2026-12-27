"""One sky match and the sensitivity of the distinct 13-object arm."""
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from archive import ROOT

navy, teal, amber, gray = '#162d48', '#087d76', '#ba471a', '#536982'
plt.rcParams.update({'text.color':navy, 'axes.labelcolor':navy, 'xtick.color':gray,
                     'ytick.color':gray, 'font.size':10, 'axes.spines.top':False,
                     'axes.spines.right':False, 'axes.edgecolor':'#becbd3'})
fig, (sky, ax) = plt.subplots(1, 2, figsize=(11.6, 5), width_ratios=(1.03,1))
fig.subplots_adjust(left=.07, right=.97, top=.79, bottom=.15, wspace=.34)
fig.text(.032,.928,'A rejected clock points to a neighboring eclipsing binary',
         fontsize=17, weight='bold')
d = pd.concat([pd.read_csv(ROOT / name) for name in ('kepler.csv', 'context.csv')]).set_index('kepoi_name')
g = pd.read_csv(ROOT/'gaia.csv').set_index('source_id').loc[2080249027360395904]
ref = d.loc['K04182.01']
def xy(r):
    return 3600*(r.ra-ref.ra)*np.cos(np.deg2rad(ref.dec)), 3600*(r.dec-ref.dec)

star = xy(g)
sky.add_patch(plt.Circle((0,0),30,fc='#f2f7fb',ec='#b1c2d0',ls='--'))
sky.scatter(*star, marker='*', s=210, c=teal, zorder=4)
sky.scatter(0,0,s=55,c=amber,zorder=4)
for name, offset in [('K07944.01',(-30,9)),('K07189.01',(-56,-17))]:
    pt = xy(d.loc[name])
    sky.scatter(*pt,c=gray, s=35,zorder=4)
    sky.annotate('KIC '+str(int(d.loc[name].kepid)), pt, xytext=offset,
                 textcoords='offset points', color=gray, fontsize=9)
    for endpoint,style in [(star,'-'),((0,0),':')]:
        sky.plot(*zip(pt,endpoint),ls=style,lw=1.2,c='#92a6b5')
sky.annotate('KOI 4182.01', (0,0), xytext=(3,-18),textcoords='offset points',
             color=amber,weight='bold',ha='center')
sky.annotate('KIC 9541127',star, xytext=(2,13), textcoords='offset points',
             color=teal,weight='bold',ha='center',bbox=dict(facecolor='white',alpha=.9,edgecolor='none',pad=1.5))
sky.set(xlim=(87,-54),ylim=(-77,75),xlabel='East offset (arcsec)',ylabel='North offset (arcsec)')
sky.set_aspect('equal')
sky.set_title('Gaia and Kepler  /  same 12.88 h cycle', fontsize=11,loc='center',pad=10)
s = pd.read_csv(ROOT/'sensitivity.csv').query("model == 'catalog'").sort_values('koi')
pos = np.arange(len(s))
ax.barh(pos,100*s.coverage,color='#c4d5e0',height=.65,label='Enough cycles and phase trials')
ax.barh(pos,100*s.full,color=teal,height=.65,label='Recovered at catalog depth')
ax.set_yticks(pos,[str(int(x[1:6]))+x[6:] for x in s.koi], fontsize=9)
ax.invert_yaxis()
ax.set(xlim=(0,100),xlabel='Fraction of 256 injected phases (%)',ylabel='KOI')
ax.set_title('Separate ground test  /  13 deep events', fontsize=11,loc='center',pad=10)
ax.legend(frameon=False, loc='center right',bbox_to_anchor=(1,.105),fontsize=8.5,
          facecolor='white')
fig.savefig(ROOT/'replay.png',dpi=165)
