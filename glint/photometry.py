"""Early selection and later test using per-event side windows and per-sector medians."""
from geometry import ROOT,GRID,P,T,I,RHO,rays,exposure,np,pd
from tess import path
from scipy.sparse import csr_matrix
import hashlib,sys,json
FIELDS=['PDCSAP_FLUX','SAP_FLUX','SAP_BKG','MOM_CENTR1','MOM_CENTR2']
ELIGIBLE=pd.read_csv(ROOT/'coverage.csv').eligible.to_numpy()
assert len(ELIGIBLE)==len(GRID) and ELIGIBLE.sum()==176
MIN_SIDE=int(np.ceil(.65*.020*P*720))
MIN_CENTER=int(np.ceil(.65*2*np.arcsin(np.sin(RHO/2)/np.sin(I))*2/(2*np.pi)*P*720))
NROT=19999
HALF=np.arcsin(np.sin(RHO/2)/np.sin(I))/np.pi

def hash_inputs():
    files=['protocol.md','geometry.py','photometry.py','tess.py','coverage.csv','selection.csv','sectors.csv',
           'early_files.csv','prediction.csv','velocity.csv','../doppler/orbits.csv','../doppler/manifest.csv']
    return {f:hashlib.sha256((ROOT/f).read_bytes().replace(b'\r\n',b'\n')).hexdigest() for f in files}

def sector(number):
    with np.load(path(number)) as d:
        raw=d['TIME']
        ok=np.isfinite(raw)&(d['QUALITY']==0)&np.isfinite(d[FIELDS[0]])&np.isfinite(d[FIELDS[1]])
        ok&=abs(((raw-T)/P+.25)%.5-.25)>.024
        t=raw[ok]
        assert np.all(np.diff(t)>0)
        cols=[]
        for k in FIELDS:
            y=d[k][ok].astype(float)
            if k in FIELDS[:2]:y=(y/np.median(y)-1)*1.e6
            else:y=y-np.nanmedian(y)
            cols.append(y)
    return t,np.column_stack(cols)

def projection(number):
    t,fields=sector(number)
    records=[];rows=[];cols=[];coeff=[]
    # Linear map from normalized flux to one fitted amplitude per covered orbit.
    for j,c in enumerate(GRID):
        lo=int(np.ceil((t[0]-T)/P-c-.038))
        hi=int(np.floor((t[-1]-T)/P-c+.038))
        for orbit in range(lo,hi+1):
            tc=T+P*(orbit+c)
            a,b=np.searchsorted(t,tc+P*np.array([-.038,.038]))
            index=np.arange(a,b)
            x=(t[index]-tc)/P
            left=x<=-.018
            right=x>=.018
            if min(left.sum(),right.sum())<MIN_SIDE:continue
            base=left|right
            w=rays(c,c+x)[0]
            use=w>0
            assert np.allclose(use,abs(x)<=HALF)
            if use.sum()<MIN_CENTER:continue
            y=w/(w@w)
            design=np.column_stack([np.ones(len(x)),x])
            mat=design[base]
            y[base]=-(mat@np.linalg.solve(mat.T@mat,design.T@y))
            assert abs(y.sum())<1.e-9 and abs(y@x)<1.e-10 and abs(y@w-1)<1.e-10
            rows.extend([len(records)]*len(index))
            cols.extend(index)
            coeff.extend(y)
            records.append(dict(sector=number,j=j,orbit=orbit,btjd=tc,left=int(left.sum()),
                right=int(right.sum()),inside=int(use.sum())))
    m=csr_matrix((coeff,(rows,cols)),shape=(len(records),len(t)))
    return t,fields,pd.DataFrame(records),m

def summarize(events):
    # The median is taken over whole orbits, with equal weight per measured event.
    g=events.groupby(['sector','j'])
    res=g[FIELDS].median()
    n=g[FIELDS].count()
    out=res.where(n>=2).reset_index()
    out['n']=n[FIELDS[0]].values
    out['phase']=GRID[out.j]
    for k in FIELDS:
        scale=out.groupby('sector')[k].transform(lambda x:1.4826*(x-x.median()).abs().median())
        out[k+'_z']=(out[k]/scale).clip(-4,4)
        out[k+'_scale']=scale
    return out

def wide(summary,field):
    return summary.pivot(index='sector',columns='j',values=field).reindex(columns=np.arange(len(GRID))).to_numpy()

def scores(summary):
    d=wide(summary,FIELDS[0]+'_z')
    n=np.sum(np.isfinite(d),axis=0)
    return pd.DataFrame(dict(j=np.arange(len(GRID)),phase=GRID,eligible=ELIGIBLE,sectors=n,
               positive=np.sum(d>0,axis=0),score=np.nansum(d,axis=0)/np.sqrt(np.maximum(n,1)),
               median_ppm=np.nanmedian(wide(summary,FIELDS[0]),axis=0),
               sap_ppm=np.nanmedian(wide(summary,FIELDS[1]),axis=0)))

def rank(z,j,seed=261136679):
    use=z[np.isfinite(z[:,j])]
    rng=np.random.default_rng(seed)
    if not len(use):return np.nan
    draws=np.array([rng.choice(q[np.isfinite(q)],size=NROT,replace=True) for q in use])
    return (1+np.sum(draws.sum(axis=0)>=use[:,j].sum()-1.e-10))/(NROT+1)

def forecast(j):
    a=pd.read_csv(ROOT.parent/'doppler/manifest.csv').query("host=='HD 39091'").copy()
    a['instrument']='HARPS'
    b=pd.read_csv(ROOT/'selection.csv').query('t_exptime<=1800').copy()
    b['instrument']='ESPRESSO'
    b['bjd']=b.t_min+2400000.5+.5*b.t_exptime/86400
    b['exptime']=b.t_exptime
    records=[]
    for d in (a,b):
        w,v=exposure(GRID[j],d.bjd,d.exptime)
        x=d[['instrument','dp_id','bjd','exptime']].copy()
        x['weight']=w;x['velocity_kms']=v
        records.append(x)
    pd.concat(records).to_csv(ROOT/'velocity.csv',index=False,float_format='%.15g')

def run(split):
    if split=='late':assert hash_inputs()==json.loads((ROOT/'lock.json').read_text())
    rows=[]
    for number in pd.read_csv(ROOT/(split+'_files.csv')).sector:
        _,y,r,m=projection(number)
        r[FIELDS]=m@y
        rows.append(r)
    events=pd.concat(rows,ignore_index=True)
    data=summarize(events)
    b=scores(data)
    if split=='early':
        best=b[b.eligible&(b.sectors>=8)].sort_values(['score','phase'],ascending=[False,True]).head(1)
        j=int(best.j.iloc[0])
        best.to_csv(ROOT/'prediction.csv',index=False,float_format='%.15g')
        forecast(j)
        (ROOT/'lock.json').write_text(json.dumps(hash_inputs(),indent=2))
    else:
        j=int(pd.read_csv(ROOT/'prediction.csv').j.iloc[0])
        k=b.iloc[j]
        p=rank(wide(data,FIELDS[0]+'_z'),j)
        ok=k.sectors>=8 and k.score>0 and p<=.01 and k.positive*3>=k.sectors*2 and k.sap_ppm>0
        pd.DataFrame([dict(**k.to_dict(),rank=p,passes=ok)]).to_csv(ROOT/'test.csv',index=False)
        print('Rank, decision',p,ok)
    for name,d in [('scores',b),('sectors',data),('events',events[events.j==j])]:
        d.to_csv(ROOT/(split+'_'+name+'.csv'),index=False,float_format='%.12g')
    print(b.iloc[[j]].to_string(index=False))
    print(data[data.j==j][['sector','n',FIELDS[0],FIELDS[1],FIELDS[0]+'_z']].round(3).to_string(index=False))

if __name__=='__main__':run('late' if '--late' in sys.argv else 'early')
