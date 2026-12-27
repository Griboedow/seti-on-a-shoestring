"""Show the individual visits, the four averages and the field rank."""
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
navy, teal, amber = '#183759', '#077d76', '#ba4a22'
plt.rcParams.update({'text.color':navy, 'axes.labelcolor':navy, 'font.size':11,
                     'xtick.color':navy,'ytick.color':navy,'axes.edgecolor':'#c6d1de',
                     'axes.spines.top':False, 'axes.spines.right':False})
fig = plt.figure(figsize=(11,6.6), layout='constrained')
gs = fig.add_gridspec(2,2, height_ratios=(1.12,1), hspace=.1, wspace=.06)
top, cells, field = fig.add_subplot(gs[0,:]), fig.add_subplot(gs[1,0]), fig.add_subplot(gs[1,1])
visits = pd.read_csv(HERE/'by_visit.csv')
scores = pd.read_csv(HERE/'calibration.csv').set_index('method')
d = pd.read_csv(HERE/'cells_2.csv',index_col=0)
fig.suptitle('LHS 1817   /   Light at the 2010 orbital phase · 4.6 µm',fontsize=17,fontweight='bold')
for ax in (top, cells, field):
    ax.set_axisbelow(True)
    ax.grid(axis='y',color='#e4e9ef')
top.set_title('Separate visits · 2014–2024',loc='left',fontweight='bold')
top.axhline(0,color=navy,lw=1)
top.axvline(11.5,color='#8494aa',ls='--',lw=1)
top.set_ylabel('Projection (% of mean)')
top.set_xlabel('Visit number')
top.set_xticks(np.arange(2,23))
top.set_xlim(1.3,22.7)
for m,label,col,mark,offset in [('raw','Original',navy,'o',-.1),('all','Corrected by field stars',teal,'D',.1)]:
    z=visits[visits.method==m]
    top.scatter(z.visit+offset,z.cosine*100,color=col,s=31,marker=mark,label=label,zorder=3)
    cells.bar(np.arange(4)+1.8*offset,scores.loc[m,d.columns].astype(float)*100,
              width=.34,color=col)
top.legend(loc='upper left',frameon=False)
cells.set_title('Four group means',loc='left',fontweight='bold')
cells.set_ylabel('Projection (% of mean)')
cells.set_xticks(range(4),['Early\neven','Early\nodd','Late\neven','Late\nodd'])
cells.set_ylim(0,1.02)
counts = d.min(axis=1)*100
field.set_title('Weakest group per star · original',loc='left',fontweight='bold')
field.hist(counts.drop(0), bins=30,color='#8fa9c1')
field.axvline(0,color=navy,lw=1)
field.axvline(counts.loc[0],color=amber,lw=2)
field.set_xlim(right=.64)
field.set_xlabel('Minimum projection (%)')
field.set_ylabel('Field stars')
field.text(counts.loc[0]-.06,field.get_ylim()[1]*.83,'LHS 1817\n+0.422%',color=amber,ha='right',fontweight='bold')
fig.savefig(HERE/'persistence.png',dpi=165)
