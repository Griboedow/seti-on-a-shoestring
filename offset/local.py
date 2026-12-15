"""Check the exact copy after removing the shared broad bandpass shape."""
from transfer import *

def narrow(x,z,name,scan,sample):
    # Reuse the original peak picks. Normalize each local 1024-channel interval
    # to its median. The predicted frequencies and controls span a sloping band.
    idx=np.flatnonzero(abs(x)<=1000)
    centre=idx[np.argmax(z[1][:,idx],axis=1)]
    a=z.reshape(2,16,-1,1024)
    sm=np.median(a,axis=3,keepdims=True)
    b=((1+a)/(1+sm)-1).reshape(z.shape)
    # Interpolate a local continuum from symmetric flanks. Compare all
    # translations, then repeat with the upper profile shifted by one row.
    time=np.arange(16)[:,None,None]
    j=centre[:,None,None]+np.arange(-1,2)[None,:,None]+DTEMP[None,None,:]
    def pick(ar):
        return sum(w*ar[time,j+k] for w,k in [(1.,0),(-.5,-9),(-.5,9)]).sum(axis=1)
    y=pick(b[1])[:,0]
    w=pick(b[0])
    ratio=y@w/(y@y)
    r=np.corrcoef(y,w[:,0])[0,1]
    core=abs(x)<=5000
    mask=abs(x[None,:]-x[centre,None])>150
    valid=mask&core[None,:]
    sub=np.stack([band[valid] for band in b])
    rho=np.corrcoef(sub)[0,1]
    within=y@w[:,0]/(y@y)
    assert np.isclose(within,ratio[0])
    return dict(sample=sample,name=name,scan=scan,ratio=ratio[0],rank=(ratio>=ratio[0]).mean(),
                at_least=(ratio>=ratio[0]).sum(),power_corr=r,local_background_corr=rho,
                shifted_corr=np.corrcoef(w[:,0],np.roll(y,1))[0,1])

def main():
    rows=[]
    for r in records.itertuples():
        x,z,t,m=data(r.date,r.field)
        rows.append(narrow(x,z,r.source,r.scan,r.date+'_'+str(r.field)))
    for r in pd.read_csv(ROOT/'predictions.csv').itertuples():
        with np.load(SCR/f'{r.name}.npz') as u:
            p=u['p'].astype(float)
            z=p/np.median(p,axis=2,keepdims=True)-1
            rows.append(narrow(u['x'],z,r.name,r.scan,'transfer'))
    m=pd.DataFrame(rows)
    print(m.round(5).to_string(index=False))
    m.to_csv(ROOT/'local.csv',index=False,float_format='%.10g')

if __name__=='__main__':main()
