"""Retrospective check of the strongest OFF response and its coherence."""
from score import *
from scipy.ndimage import gaussian_filter1d
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

def diagnostic():
    rows=pd.read_csv(ROOT/'tracks.csv').query("frame=='sky'").sort_values('scan')
    fits=[]
    fig,ax=plt.subplots(2,3,figsize=(11.9,6.35))
    fig.subplots_adjust(left=.075,right=.965,top=.785,bottom=.18,wspace=.16,hspace=.41)
    navy,gray='#152f47','#60788a'
    fig.text(.028,.924,'HIP 13402   /   Three days after MLc1',weight='bold',color=navy,fontsize=19)
    fig.text(.028,.866,'Predicted sky-frame tracks in white. Each lower panel points away from the target. All panels use the same power scale.',color=gray,fontsize=10.4)
    for row in rows.itertuples():
        f,p,h=read(row.scan)
        axis=ax[row.scan%2,row.scan//2]
        x=f-row.mid_hz
        u=abs(x)<1700
        # Power relative to each integration median, smoothed in frequency only.
        raw=p[:,u].astype(float)/np.median(p,axis=1)[:,None]-1
        T=(np.arange(16)-7.5)*dt
        z=gaussian_filter1d(raw,23/step,axis=1)
        im=axis.imshow(z*100,origin='lower',extent=(x[u][0]-step/2,x[u][-1]+step/2,-8*dt,8*dt),
                       aspect='auto',vmin=-8,vmax=8,cmap='magma')
        axis.plot(T*row.slope_hz_s,T,color='white',lw=1.6,ls='--')
        axis.set(xlim=(-675,675),xticks=[-500,0,500],yticks=[-100,0,100])
        if row.scan//2:
            axis.set_yticklabels([])
        else:
            axis.set_ylabel('Seconds from centre',fontsize=9)
        axis.tick_params(labelsize=9,length=3,colors=navy)
        if row.scan%2:
            axis.set_xlabel('Hz from predicted midpoint',fontsize=9,color=gray)
        axis.set_title(f'{row.scan//2+1}     {row.source}     '+('comparison' if row.scan%2 else 'target'),loc='left',fontsize=10.3,weight='bold',color=navy)
        # Match the width while varying the trial drift. Fixed centre, and up to
        # half a kHz either way. These are exploratory fits.
        for key,d in [('predicted',row.slope_hz_s),('flat',0.)]+[('free',d) for d in np.arange(-3,3.01,.05)]:
            W=np.hypot(row.sigma_hz,d*dt/np.sqrt(12))
            q=gaussian_filter1d(raw,W/step,axis=1)
            offset=np.arange(-500,501,2.)
            Z=np.stack([sum(c*np.interp(offset+d*t+s*W,x[u],v) for c,s in [(1,0),(-.5,6),(-.5,-6)]) for t,v in zip(T,q)])
            avg=Z.mean(axis=0)*np.sqrt(2)/(1-np.exp(-9))
            k=avg.argmax()
            fits.append(dict(scan=row.scan,field=row.source,method=key,rate=d,at_forecast=avg[250],
                              peak=avg[k],peak_offset=offset[k],rows_positive=int((Z[:,k]>0).sum())))
    cax=fig.add_axes([.09,.063,.22,.017])
    cb=fig.colorbar(im,cax=cax,orientation='horizontal')
    cb.ax.tick_params(labelsize=8,colors=gray)
    fig.text(.338,.060,'Power relative to the median of each integration (%)   /   Smoothed over frequency with σ = 23 Hz',color=gray,fontsize=9)
    fig.savefig(ROOT/'later.png',dpi=150)
    fits=pd.DataFrame(fits)
    fits.to_csv(ROOT/'diagnostics.csv',index=False,float_format='%.10g')
    best=fits.loc[fits.groupby(['scan','method']).peak.idxmax()]
    print(best[best.scan==5].round(5).to_string(index=False))
    print('flat',fits.query("method=='flat'").at_forecast.round(4).to_list())
if __name__=='__main__':
    diagnostic()
