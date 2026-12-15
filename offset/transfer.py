"""Apply the upper-track prediction without optimizing any lower-band frequency."""
from verify import *

RATIO=.08021838

def test(x,z,t,name,scan,sample):
    idx=np.flatnonzero(abs(x)<=1000)
    centre=idx[np.argmax(z[1][:,idx],axis=1)]
    j=centre[:,None,None]+np.arange(-1,2)[None,:,None]+DTEMP[None,None,:]
    assert j.min()>=0 and j.max()<len(x)
    strong=z[1,np.arange(16)[:,None],j[:,:,0]].sum(axis=1)
    weak=z[0,np.arange(16)[:,None,None],j].sum(axis=1)
    ratio=strong@weak/(strong@strong)
    assert np.isclose(ratio[0],np.dot(strong,weak[:,0])/np.dot(strong,strong))
    rank=(ratio>=ratio[0]).mean()
    a,b=weak[:8,0].sum(),weak[8:,0].sum()
    row=dict(sample=sample,scan=scan,name=name,ratio=ratio[0],rank=rank,at_least=(ratio>=ratio[0]).sum(),
        upper=strong.sum(),lower=a+b,first=a,last=b,pass_test=bool(a>0 and b>0 and rank<=.01 and .5<=ratio[0]/RATIO<=2),
        median_abs_jump_hz=np.median(abs(np.diff(x[centre]))),peak_upper=strong.max(),
        step_hz=(x[-1]-x[0])/(len(x)-1),prediction_sum=strong.sum()*RATIO)
    series=pd.DataFrame(dict(sample=sample,scan=scan,name=name,seconds=t,offset_hz=x[centre],
                        upper=strong,lower=weak[:,0],expected=strong*RATIO))
    return row,series,ratio

def main(partial=False):
    results=[]
    series=[]
    control={'channels':DTEMP}
    def add(*a):
        r,s,l=test(*a)
        results.append(r)
        series.append(s)
        control[str(r['scan'])]=l
    for r in records.itertuples():
        x,z,t,m=data(r.date,r.field)
        add(x,z,t,r.source,r.scan,r.date+'_'+str(r.field))
    for r in pd.read_csv(ROOT/'predictions.csv').itertuples():
        path=SCR/f'{r.name}.npz'
        if not path.exists():
            print('not available',r.name)
            continue
        with np.load(path) as a:
            p=a['p'].astype(float)
            z=p/np.median(p,axis=2,keepdims=True)-1
            add(a['x'],z,(np.arange(16)+.5)*float(a['dt']),r.name,r.scan,'transfer')
    df=pd.DataFrame(results)
    print(df[['sample','name','ratio','rank','first','last','pass_test','median_abs_jump_hz']].round(5).to_string(index=False))
    if not partial:
        df.to_csv(ROOT/'test.csv',index=False,float_format='%.12g')
        pd.concat(series,ignore_index=True).to_csv(ROOT/'tracks.csv',index=False,float_format='%.12g')
        pd.DataFrame(control).to_csv(ROOT/'translations.csv.gz',index=False,float_format='%.9g',
                                     compression=dict(method='gzip',mtime=0))
if __name__=='__main__':main('--partial' in sys.argv)
