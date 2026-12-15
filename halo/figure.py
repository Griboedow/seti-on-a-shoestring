"""Plot measured response against calibrated-pixel injections and real planets."""
from train import *
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

blue,orange,grey,navy='#087478','#bc502e','#63778b','#172d42'
q=pd.read_csv(ROOT/'counterfactual.csv')
c=pd.read_csv(ROOT/'common.csv').set_index('series')
a=pd.read_csv(ROOT.parent/'halo_control'/'results.csv').sort_values('ratio')
full=c.loc['direct','scale']
wing=c.loc['inferred','scale']
fig,(left,right)=plt.subplots(1,2,figsize=(12,6.35),gridspec_kw={'width_ratios':[1.07,1]})
fig.subplots_adjust(left=.075,bottom=.18,right=.967,top=.75,wspace=.61)
fig.text(.032,.93,'What remains when the brightest column is removed?',fontsize=19,weight='bold',color=navy)
fig.text(.032,.871,'HD 139139    /    28 dips    /    3,729 exposures in common    /    12 reference observations of confirmed planets',fontsize=11,color=grey)
left.set_title('Artificial dips in HD 139139',loc='left',color=navy,fontsize=12,weight='bold',pad=14)
bins=np.linspace(-1,2.1,33)
for s,col,label in [('column',orange,'One column affected'),('shared',blue,'Whole image dimmed')]:
    y=q.loc[q.series==s,'scale']
    left.hist(y,bins=bins,histtype='stepfilled',color=col,alpha=.27)
    left.hist(y,bins=bins,histtype='step',color=col,label=label,lw=1.5)
left.axvline(wing,c=navy,ls='--',lw=1.8,zorder=3,label=f'Observed on common frames ({wing:.2f})')
left.legend(loc='upper left',fontsize=9.5,frameon=False)
left.set_ylim(0,55)
left.set_xlim(-.99,2.0)
left.set_ylabel('Count out of 256 placements',color=grey)
left.set_xlabel('Reconstructed fraction of nominal depth',color=navy)
right.set_title('Transfer in actual transits',loc='left',color=navy,fontsize=12,weight='bold',pad=14)
right.axvline(1,c=blue,ls='--',lw=1)
right.axvline(0,c=grey,lw=.8,alpha=.55)
labels=['HD 139139']
right.errorbar(wing/full,0,xerr=c.loc['direct_minus_inferred','scatter']/full,fmt='D',ms=7,color=orange,capsize=3)
for j,r in enumerate(a.itertuples(),1):
    labels.append(r.name+('  '+r.campaign.upper() if r.name=='K2-330 b' else ''))
    right.errorbar(r.ratio,j,xerr=r.difference_n/r.direct,color=blue if r.reliable else '#98abba',marker='o',ms=6,lw=1.5,capsize=3)
right.set_yticks(range(len(labels)),labels)
right.set_ylim(-.6,len(labels)-.4)
right.set_xlim(-.55,2.4)
right.set_xlabel('Reconstructed depth / direct depth',color=navy)
for ax in (left,right):
    ax.spines[['left','right','top']].set_visible(False)
    ax.spines['bottom'].set_color('#cfd6dd')
    ax.tick_params(length=0,pad=6,colors=navy)
    ax.grid(axis='y',color='#e0e7e9',alpha=.6,lw=.7)
    ax.set_axisbelow(True)
fig.text(.032,.063,'The four teal controls met the fixed coverage and precision cuts. Horizontal bars use scatter across shifted times divided by the direct depth.',fontsize=9.7,color=grey)
fig.text(.032,.027,'The injection test refits outlier masks. The data point uses the common mask so both observed depths refer to identical exposures.',fontsize=9.7,color=grey)
fig.savefig(ROOT/'recovery.png',dpi=155,facecolor='white')
