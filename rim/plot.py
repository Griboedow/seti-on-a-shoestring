"""Plot measured light curves and the maximum model response at fixed colors."""
from heat import *
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

blue,teal,amber,ink='#2e578a','#087e80','#b34a22','#142d45'
plt.rcParams.update({'font.size':10,'text.color':ink,'axes.labelcolor':ink,'axes.spines.top':False,
                     'axes.spines.right':False,'axes.edgecolor':'#9baec0','xtick.color':ink,'ytick.color':ink})
fig=plt.figure(figsize=(12.7,6.3))
g=fig.add_gridspec(2,2,hspace=.22,wspace=.3,width_ratios=[1.26,1])
fig.subplots_adjust(left=.085,bottom=.18,right=.967,top=.77)
fig.text(.032,.93,'A heated rim can match the colors but struggles with the variation',size=16.7,weight='bold')
fig.text(.033,.86,'LHS 1817    /    The visible inner wall is hottest near phase zero, when the red dwarf passes behind the white dwarf.',size=11.2)
b,base,ratios=binary_parameters(.80)
n=512
for j in range(2):
    a=fig.add_subplot(g[j,0])
    v=campaigns['four',j]
    f=fit(*series(v))[0][0]
    x=(v.phase+.5)%1-.5
    a.errorbar(x,(v.relative/f-1)*100,yerr=100*v.error/f,fmt='o',ms=5.1,color=amber,mec='white',mew=.55,
                   lw=.95,capsize=1.5,zorder=3,label='WISE, March 2010')
    ph=np.arange(n)/n-.5
    for faces,color,label in [(1,blue,'One emitting face'),(2,teal,'Two emitting faces')]:
        S,T=curve(b,b['crit'],faces,'rim',n)
        net=net_spectrum(S.mean(axis=1),ratios)[0]
        h=(measured[1]-base[1])/net[1]
        z=S[0,:,j+1]
        y=h*(z-z.mean())/(base[j]+net[j]*h)
        a.plot(ph,100*np.roll(y,n//2),color=color,lw=2,label=label)
    a.set(ylabel=['4.6 μm change (%)','12 μm change (%)'][j],xlim=(-.5,.5))
    a.grid(axis='y',color='#e4edf1')
    a.axvline(0,color='#9baec0',lw=.8,ls='--',zorder=0)
    if not j:
        a.set_xticklabels([])
        a.set_title('At the stability edge    /    0.80 solar-mass companion',loc='left',size=11.2,weight='bold',pad=10)
        handles,labels=a.get_legend_handles_labels()
    else:a.set_xlabel('Orbital phase from conjunction')
fig.legend(handles,labels,ncol=3,loc='lower left',bbox_to_anchor=(.064,.023),fontsize=8.9,frameon=False)
a=fig.add_subplot(g[:,1])
q=pd.read_csv(ROOT/'limits.csv')
q=q[(q.width==1)&(q.test=='joint')]
a.set_title('Largest simultaneous response',loc='left',size=11.2,weight='bold',pad=10)
for mode,color,label in [('patch',blue,'Single visible direction'),('rim',teal,'Full cylindrical rim')]:
    p=q[q['mode']==mode]
    a.plot(p.wd_mass,p.fraction*100,marker='o',ms=6.5,color=color,mec='white',mew=.7,lw=2,label=label)
a.grid(axis='y',color='#e4edf1')
a.axhline(100,color=amber,lw=1.5,ls='--')
a.text(.61,102.5,'Both observed amplitudes',color=amber,fontsize=10)
a.set(xlim=(.575,1.025),ylim=(35,110),ylabel='Fraction of both March amplitudes (%)',xlabel='White dwarf mass (solar masses)')
a.set_xticks(MASSES)
a.legend(loc='lower right',frameon=False,fontsize=9.6)
fig.text(.57,.054,'Mean colors may each vary by one adopted error scale.',size=9.4)
fig.savefig(ROOT/'rim.png',dpi=180)
