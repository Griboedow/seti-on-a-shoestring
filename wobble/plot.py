"""Plot the held-out prediction and the full-sample angular orbit separately."""
from equations import *
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

t=pd.read_csv(ROOT/'binary_test.csv')
fit=pd.read_csv(ROOT/'free.csv').iloc[0]
blue,teal,amber,ink='#2e578a','#087e80','#b34a22','#142d45'
plt.rcParams.update({'font.size':10,'text.color':ink,'axes.labelcolor':ink,'axes.spines.top':False,
                     'axes.spines.right':False,'axes.edgecolor':'#9baec0','xtick.color':ink,'ytick.color':ink})
fig,(a,b)=plt.subplots(1,2,figsize=(11.5,5.75),gridspec_kw={'width_ratios':[1.06,1]})
fig.subplots_adjust(left=.075,bottom=.22,right=.977,top=.77,wspace=.24)
fig.text(.032,.93,'A 7.44-hour orbit predicts where Gaia will see LHS 1817',size=17.6,weight='bold')
fig.text(.033,.86,'The initial 50 visits fix the orbital signal. The remaining 64 test its direction and timing.',size=11.2)
a.set_title('Test data    /    later visits',loc='left',size=11.6,weight='bold',pad=10)
a.plot([-.52,.52],[-.52,.52],color='#889caf',lw=1.5,zorder=1)
a.axvline(0,color='#dbe3eb',lw=1,zorder=0)
a.axhline(0,color='#dbe3eb',lw=1,zorder=0)
for k,label,color in [(False,'Other 14 time groups',teal),(True,'One group of 40 visits',blue)]:
    z=t[(t.group==26)==k]
    a.scatter(z.predicted,z.measured,s=32,c=color,edgecolors='white',linewidths=.55,label=label,zorder=3)
a.set(xlim=(-.48,.5),ylim=(-.64,.57),xlabel='Predicted displacement (mas)',ylabel='Measured displacement (mas)')
a.legend(loc='upper left',frameon=False,fontsize=9)
a.text(.465,-.51,'RMS error   0.265 → 0.092 mas',ha='right',weight='bold',size=10)
b.set_title('Sky projection    /    all 114 visits',loc='left',size=11.6,weight='bold',pad=10)
b.set(xlim=(-.49,.49),ylim=(-.43,.43),xlabel='East displacement (mas)',ylabel='North displacement (mas)',aspect='equal')
b.grid(color='#e1eaf2',zorder=0)
def orbit(phase):
    return np.outer(np.sin(phase*2*np.pi),[fit.se,fit.sn])+np.outer(np.cos(phase*2*np.pi),[fit.ce,fit.cn])
z=orbit(np.linspace(0,1,1000))
b.plot(z[:,0],z[:,1],lw=2.3,color=blue,zorder=2)
for p,label,xy in [(0,'0',(0,-14)),(.25,'¼',(14,0)),(.5,'½',(0,14)),(.75,'¾',(-14,0))]:
    pt=orbit(p)[0]
    b.scatter(*pt,s=45,c=amber,edgecolors='white',lw=.6,zorder=3)
    b.annotate(label,pt,xytext=xy,textcoords='offset points',ha='center',va='center',fontsize=11,color=amber,weight='bold')
b.annotate('',orbit(.13)[0],xytext=orbit(.09)[0],arrowprops=dict(arrowstyle='->',lw=2,color=blue))
b.text(0,.033,'0.374 × 0.325 mas',ha='center',fontsize=11,weight='bold')
b.text(0,-.055,'Fitted semiaxes',ha='center',fontsize=9.6)
fig.text(.032,.085,'Each point on the left is a one-dimensional measurement along the scan, after fitting position, proper motion and parallax.',size=9.6)
fig.text(.032,.046,'The ellipse is a fit to the combined light of both stars. Fractions mark spectroscopic phase. One mas is one milliarcsecond.',size=9.6)
fig.savefig(ROOT/'orbit.png',dpi=180)
