"""Audit what produced each of the eight selected catalogue detections."""
from confirm import *

def inspect(r):
    path=SCR/(r.star+'_early_0.npz')
    with np.load(path) as a:
        x=a['f']-r.hz
        z=robust(a['p'])
        t=(np.arange(len(z))+.5)*float(a['tsamp'])
    df=(x[-1]-x[0])/(len(x)-1)
    j=np.rint((t*r.drift-x[0])/df).astype(int)
    width=int(5000/df)
    shift=np.arange(-width,width+1)
    y=z[np.arange(len(t))[:,None],j[:,None]+shift[None,:]]
    u=np.stack([y[:,i:i+len(shift)-2] for i in [0,1,2]]).sum(axis=0)
    power=u.sum(axis=0)
    total=(power-np.median(power))/(1.4826*np.median(abs(power-np.median(power))))
    k=np.argmax(total)
    i=np.argmax(total[width-6:width+5])+width-6
    row=dict(star=r.star,scan=r.early_scan,source_hz=r.hz,expected_hz_s=r.drift,
             nearest_best_hz=shift[i+1]*df,nearest_z=total[i],nearest_max=u[:,i].max(),nearest_positive=(u[:,i]>0).sum(),
             wide_hz=shift[k+1]*df,wide_z=total[k],wide_max=u[:,k].max(),wide_positive=(u[:,k]>0).sum())
    return row

def main():
    a=pd.DataFrame([inspect(r) for r in forecast.itertuples()])
    print(a.round(3).to_string(index=False))
    a.to_csv(ROOT/'neighborhood.csv',index=False,float_format='%.10g')
if __name__=='__main__':main()
