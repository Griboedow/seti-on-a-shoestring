"""Follow the exact predicted frequency interval, then freeze one forecast per direction."""
from align import ROOT,SCR,np,pd,sys,sky,save
from hits import width
from retrieve import loaded,digest,verify
from dataclasses import dataclass

def scale(x):
    centre=np.median(x,axis=-1,keepdims=True)
    s=1.4826*np.median(abs(x-centre),axis=-1,keepdims=True)
    assert np.isfinite(s).all() and (s>0).all()
    return centre,s

def normalize(x):
    length=x.shape[1]
    chunks=np.pad(x,((0,0),(0,(-length)%256)),mode='reflect').reshape((len(x),-1,256))
    centre,s=scale(chunks)
    return ((chunks-centre)/s).reshape(len(x),-1)[:,:length]

@dataclass
class Spectrum:
    values:np.ndarray
    first:float
    step:float
    rates:np.ndarray
    dt:float

    def indices(self,frequency):
        return (self.rates[:,None]*frequency-self.first)/self.step

    def trace(self,frequency):
        x=self.indices(frequency)
        j=np.floor(x).astype('i4')
        assert j.min()>=0 and j.max()+1<self.values.shape[1]
        a=np.arange(len(self.values))[:,None]
        y=self.values[a,j]*(1.+j-x)+self.values[a,j+1]*(x-j)
        return np.clip(y,-8.,8.).mean(0)

def spectrum(row,star):
    meta,f,y=loaded(row.key)
    assert meta['sha256_power']==digest(y)==row.sha256_power
    assert np.allclose(np.diff(f),-row.foff*1.e6,rtol=0,atol=2.e-6)
    t=sky.Time(row.tstart+(np.arange(row.nt)+.5)*row.tsamp/86400.,format='mjd',scale='utc',location=sky.GBT)
    n=sky.xyz([star.RArad],[star.DErad])[0]
    east=sky.xyz([star.RArad+90.],[0.])[0]
    mu=sky.MAS*(star.pmRA*east+star.pmDE*np.cross(n,east))
    pos=sky.get_body_barycentric_posvel('earth',t)[0].xyz.to_value(sky.u.au).T
    direction=sky.unit(n+(t.tt.jyear-1991.25)[:,None]*mu-star.Plx*sky.MAS*pos)
    rates=sky.factors(t,direction)[0]
    if row.part%2==0:
        approx=row.target_hz+row.drift*((t.mjd-row.log_mjd)*86400.)
        assert np.max(abs(rates*row.ssb_hz-approx))<.5
    return Spectrum(normalize(y.astype(float)),f[0],-row.foff*1.e6,rates,row.tsamp)

def controls(r):
    rng=np.random.default_rng([65612,int(r.hip)])
    shift=np.arange(36000.,155000.,10.)
    return r.ssb_hz+rng.choice(np.r_[-shift,shift],4095,replace=False)

def grid(r):
    n=width(r.rv_err)
    return r.ssb_hz+np.arange(-n,n+1,dtype=float)

def values(spectra,frequency):
    result=[]
    for a,b in zip(spectra[::2],spectra[1::2]):
        x,y=a.trace(frequency),b.trace(frequency)
        result.extend((x,y,x-y))
    return np.stack(result)

def select(x):
    # Rows for each of the two visits are target, comparison, and their difference.
    return int(np.argmax(x[[0,2,3,5]].min(0)))

def early(x):
    scores=x[[0,2,3,5]]
    return bool(scores.min()>=3. and x[[1,4]].max()<3.)

def late(x,control):
    rank=(1+(control>=x[:,None]).sum(1))/(control.shape[1]+1.)
    adjusted=min(1.,24.*max(rank[0],rank[2]))
    return dict(p_target=rank[0],p_difference=rank[2],adjusted=adjusted,
                passed_late=bool(min(x[0],x[2])>=3. and x[1]<3. and adjusted<=.05))

def inputs(side):
    spec=pd.read_csv(ROOT/f'{side}_files.csv')
    plan=pd.read_csv(ROOT/'archive.csv')
    rows=plan.merge(spec,validate='one_to_one',on='key')
    assert set(rows.part)==({'early':{0,1,2,3},'late':{4,5}}[side])
    assert len(rows)==len(plan)*(2 if side=='early' else 1)//3
    return rows

def study(is_late=False):
    if is_late:
        verify()
        planned=pd.read_csv(ROOT/'predictions.csv').set_index('hip')
    stars=sky.catalog()
    table=inputs('late' if is_late else 'early')
    results=[]
    for hip,g in table.groupby('hip',sort=False):
        r=g.iloc[0]
        specs=[spectrum(z,stars.loc[hip]) for z in g.sort_values('part').itertuples()]
        ctrl=values(specs,controls(r))
        c,s=scale(ctrl)
        if is_late:
            pick=planned.loc[hip]
            freq=np.array([pick.frequency])
            norm=(values(specs,freq)-c)/s
            x=norm[:,0]
            check=late(x,(ctrl-c)/s)
            results.append(dict(hip=hip,frequency=freq[0],target=x[0],comparison=x[1],
                      difference=x[2],**check,passed=bool(check['passed_late'] and pick.early)))
        else:
            freq=grid(r)
            norm=(values(specs,freq)-c)/s
            j=select(norm)
            x=norm[:,j]
            results.append(dict(hip=hip,receiver=g.receiver.iloc[0],frequency=freq[j],shift_hz=freq[j]-r.ssb_hz,
                 bins=len(freq),on1=x[0],off1=x[1],diff1=x[2],on2=x[3],off2=x[4],diff2=x[5],
                 weakest=min(x[0],x[2],x[3],x[5]),early=early(x)))
        print(hip,flush=True)
    d=pd.DataFrame(results)
    save(d,'validation.csv' if is_late else 'predictions.csv')
    verify(create=not is_late)
    print(len(d),'tested',int(d['passed' if is_late else 'early'].sum()),'passed')
if __name__=='__main__':study('--late' in sys.argv)
