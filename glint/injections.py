"""Inject a single plane at each eligible phase, including selection and validation."""
from photometry import ROOT,GRID,P,T,ELIGIBLE,HALF,rays,projection,FIELDS,rank,scores,np,pd
from scipy.sparse import csr_matrix
PHASES=np.flatnonzero(ELIGIBLE)
LEVELS=np.array([0.,3.,10.61,30.,100.,300.])

def amplitudes(record):
    t,fields,events,m=projection(record.sector)
    cycle=(t-T)/P
    row=[];column=[];vals=[]
    for col,j in enumerate(PHASES):
        good=np.flatnonzero(abs((cycle-GRID[j]+.5)%1-.5)<HALF)
        row.extend(good)
        column.extend([col]*len(good))
        vals.extend(rays(GRID[j],cycle[good])[0])
    h=csr_matrix((vals,(row,column)),shape=(len(t),len(PHASES)))
    injected=(m@h).toarray()
    a=m@fields[:,:2]
    # The event regression cancels a constant exactly. A common sector
    # normalization of the fields and pulse is used throughout.
    outcome=np.full((len(LEVELS),2,len(GRID),len(PHASES)),np.nan)
    for j,g in events.groupby('j'):
        idx=g.index.values
        if ELIGIBLE[j]:
            k=np.searchsorted(PHASES,j)
            assert np.allclose(injected[idx,k],1.,atol=1.e-9)
        if len(g)<2:continue
        for f,c in enumerate([1.,record.crowding]):
            y=a[idx,f][None,:,None]+c*LEVELS[:,None,None]*injected[idx][None,:,:]
            outcome[:,f,j]=np.median(y,axis=1)
    return outcome

def evaluate(split):
    files=pd.read_csv(ROOT/f'{split}_files.csv')
    parts=[]
    for r in files.itertuples():
        parts.append(amplitudes(r).astype('f4'))
        print('Built',r.sector,flush=True)
    data=np.stack(parts)
    del parts
    center=np.nanmedian(data[:,:,0],axis=2,keepdims=True)
    scale=1.4826*np.nanmedian(abs(data[:,:,0]-center),axis=2,keepdims=True)
    z=np.clip(data[:,:,0]/scale,-4,4)
    n=np.sum(np.isfinite(z),axis=0)
    value=np.nansum(z,axis=0)/np.sqrt(np.maximum(n,1))
    original=pd.read_csv(ROOT/f'{split}_scores.csv')
    assert np.allclose(original.score,value[0,:,0],atol=1.e-5)
    return data,n,z,value

def run():
    early,n,_,e=evaluate('early')
    picked=np.argmax(np.where(ELIGIBLE[None,:,None]&(n>=8),e,-np.inf),axis=1)
    assert np.all(picked[0]==pd.read_csv(ROOT/'prediction.csv').j.iloc[0])
    del early,n,e
    late,n,z,v=evaluate('late')
    rows=[]
    for a,amp in enumerate(LEVELS):
        for k,g in enumerate(PHASES):
            j=picked[a,k]
            dist=abs(GRID[j]-GRID[g])
            near=dist<=HALF
            pos=int(np.sum(z[:,a,j,k]>0))
            count=n[a,j,k]
            sap=np.nanmedian(late[:,a,1,j,k])
            p=rank(z[:,a,:,k],j)
            ok=count>=8 and v[a,j,k]>0 and p<=.01 and pos*3>=count*2 and sap>0
            rows.append(dict(amplitude=amp,phase=GRID[g],choice=GRID[j],near=near,
                    later_sectors=count,positive=pos,score=v[a,j,k],later_rank=p,
                    late_median=np.nanmedian(late[:,a,0,j,k]),sap_ppm=sap,
                    passes=ok,recovered=bool(amp>0 and near and ok)))
    d=pd.DataFrame(rows)
    d.to_csv(ROOT/'pulse_trials.csv',index=False,float_format='%.10g')
    assert d.query('amplitude==0').later_rank.nunique()==1
    assert np.isclose(d.iloc[0].later_rank,pd.read_csv(ROOT/'test.csv')['rank'].iloc[0],atol=.0001)
    total=d.groupby('amplitude').agg(placements=('choice','size'),selected_in_window=('near','sum'),
          later_pass=('passes','sum'),recovered=('recovered','sum')).reset_index()
    total.to_csv(ROOT/'pulse_counts.csv',index=False)
    print(total.to_string(index=False),flush=True)

if __name__=='__main__':run()
