"""Visual comparison of a predicted optical variation with its measured counterpart."""
from modulation import *
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ink='#10253D';grey='#526981';teal='#007B77';dark='#27559B';gold='#BD4A15'
plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False,
        'text.color':ink,'axes.labelcolor':ink,'xtick.color':grey,'ytick.color':grey,
        'axes.edgecolor':'#c1ccd1','axes.titleweight':'bold','axes.titlepad':11})
fig=plt.figure(figsize=(12,7.15))
fig.text(.059,.935,'LHS 1817   /   Did optical light follow the infrared?',fontsize=20,weight='bold')
fig.text(.059,.88,'A 5.7% infrared variation predicts the orange line if the same fractional change persisted in red optical light.',fontsize=11.6,color=grey)
points=pd.read_csv(ROOT/'points.csv')
results=pd.read_csv(ROOT/'test.csv')
coverage=pd.read_csv(ROOT/'coverage.csv')
for i,name in enumerate(('March','September')):
    tag=name+'_90'
    c=coverage[coverage.window==tag].iloc[0]
    v=points[points.window==tag]
    t=results[(results.window==tag)&(results.method=='raw')].iloc[0]
    x=v.partial_template*AMP*100
    y=v.partial_logflux*100
    a=fig.add_axes([.09+i*.46,.388,.396,.36])
    a.plot([-8,8],[-8,8],lw=1.6,ls='--',color=gold,label='Equal response')
    a.scatter(x,y,s=14,alpha=.59,edgecolors='none',color=dark,label='MEarth data')
    a.plot([-8,8],np.array([-8,8])*t.amplitude/AMP,c=teal,lw=2.2,label='Fitted response')
    a.set(xlim=(-8,8),ylim=(-8,8),xlabel='Expected optical change (%)')
    if not i:a.set_ylabel('Measured optical change (%)')
    a.set_title(name+' 2010   /   '+str(len(v))+' optical measurements',loc='left')
    a.text(.03,.93,f'Fitted amplitude   {100*t.amplitude:+.2f}% ± {100*t.cluster_se:.2f}%',transform=a.transAxes,
           va='top',weight='bold',color=teal)
    a.grid(alpha=.14)
    if i:a.legend(loc='lower right',frameon=False,fontsize=8.5)
    b=fig.add_axes([.09+i*.46,.136,.396,.10])
    m=.5*(c.wise_first+c.wise_last)
    b.axvspan(c.wise_first-m,c.wise_last-m,ymax=.58,color=gold,alpha=.60)
    b.vlines(v.bjd-m,0,.57,colors=dark,alpha=.60)
    b.text(.015,.96,'Nearest optical point   '+f'{c.nearest_days:.2f} d from WISE',transform=b.transAxes,va='top',fontsize=9.6)
    b.set(xlim=(-30,60),ylim=(0,1.1),yticks=[],xlabel='Days from the WISE visit')
    b.spines['left'].set_visible(False)
fig.text(.06,.018,'Both axes in the top panels remove nightly offsets and the double wave. The lower panels mark the WISE interval in orange and MEarth times in blue.',fontsize=9.2,color=grey)
fig.savefig(ROOT/'redlight.png',dpi=166,facecolor='white')
