"""Show the shared drift and quantitative transfer to the ten fixed scans."""
from verify import *

x,z,t,m=data('early',0)
test=pd.read_csv(ROOT/'test.csv')
other=test.query("sample=='transfer'").iloc[::-1]
r0=float(pd.read_csv(ROOT/'result.csv').weak_to_strong.iloc[0])
blue,teal,amber,ink='#2e578a','#087e80','#b34a22','#142d45'
plt.rcParams.update({'font.size':10,'text.color':ink,'axes.labelcolor':ink,'axes.spines.top':False,
                     'axes.spines.right':False,'axes.edgecolor':'#9baec0','xtick.color':ink,'ytick.color':ink})
fig=plt.figure(figsize=(12.4,6.6))
fig.subplots_adjust(left=.075,bottom=.2,right=.978,top=.81)
g=fig.add_gridspec(2,3,width_ratios=[1,1,1.25],height_ratios=[1.6,1],wspace=.37,hspace=.46)
fig.text(.032,.94,'One drifting signal, two places in the spectrum',size=18,weight='bold')
fig.text(.033,.885,'The same waveform appears exactly 2,929,687.5 Hz lower. Its relative power predicts weak copies in ten other directions.',size=11)
idx=np.flatnonzero((x>-50)&(x<18))
hx=(x[1]-x[0])/2
for i,k in enumerate([1,0]):
    a=fig.add_subplot(g[0,i])
    r=[r0,1.][k]
    im=a.imshow(np.arcsinh(np.maximum(z[k][:,idx]/r,0)/4),origin='lower',extent=(x[idx[0]]-hx,x[idx[-1]]+hx,0,t[-1]+t[0]),
                cmap='magma',aspect='auto',vmin=0,vmax=4.4,interpolation='nearest')
    a.set_title(['Upper band    /    HIP 53350','Lower band    /    scaled ×12.47'][i],loc='left',size=10.4,weight='bold',pad=8)
    a.set_xlabel('Hz from '+['1,692,029,900.5','1,689,100,213'][i])
    a.set_yticks([0,60,120,180,240])
    if not i:a.set_ylabel('Seconds into scan')
    else:a.set_yticklabels([])
a=fig.add_subplot(g[1,:2])
y=pd.read_csv(ROOT/'tracks.csv').query("sample=='early_0'")
a.plot(t,y.expected,color=blue,lw=2.2,label='Predicted from upper band')
a.scatter(t,y.lower,marker='o',color=amber,s=25,edgecolors='white',lw=.6,zorder=3,label='Measured in lower band')
a.set(xlabel='Seconds into scan',ylabel='Excess power',xlim=(0,292))
a.legend(fontsize=9,loc='upper left',frameon=False)
a.grid(axis='y',color='#dde5ea',zorder=0)
b=fig.add_subplot(g[:,2])
b.set_title('Ten additional GBT runs',loc='left',size=11.2,weight='bold',pad=9)
b.axvline(100*r0,ls='--',color=amber,lw=1.6)
yy=np.arange(len(other))
b.scatter(other.ratio*100,yy,s=52,c=teal,edgecolors='white',lw=.65,zorder=3)
for j,row in enumerate(other.itertuples()):
    b.text(8.83,j,f'{100*row.ratio:.2f}%',ha='right',va='center',color=teal,fontsize=9.6)
b.set_yticks(yy,other.name)
b.set_xticks([7,7.5,8,8.5])
b.tick_params(axis='y',length=0,pad=7)
b.set(xlim=(6.93,8.87),ylim=(-.65,10.22),xlabel='Lower / upper excess power (%)')
b.grid(axis='y',color='#e4edf1',zorder=0)
b.text(7.96,9.78,'8.02% forecast',color=amber,ha='right',fontsize=9.5)
fig.text(.032,.066,'Images use the same nonlinear brightness scale after rescaling. The line plot sums three channels in units of each row’s median.',size=9.5)
fig.text(.032,.034,'In each new scan the predicted frequency ranked first among 2,551 placements. Both bands share the same receiver.',size=9.5)
fig.savefig(ROOT/'copies.png',dpi=180)
