"""Replay the five fixed TESS flash forecasts on independent Kepler data."""
import sys
from pathlib import Path
HERE=Path(__file__).resolve().parent
sys.path.append(str(HERE.parent/'facets'))
import model as m
from model import np,pd,csr_matrix
from survey import table,verify
import retrieve as archive

# Kepler's own long cadence and exposure duration are recorded with each file.
SUB=(np.arange(9)+.5)/9-.5

def clear(p,dt):
    return .8*p.pl_trandur/24+dt

class Integrated(m.Geometry):
    def __init__(self,p,dt):
        super().__init__(p)
        self.dt=dt
        self.ok=abs((m.ANGLES+.25)%.5-.25)>(self.half+clear(p,dt)/self.period)
        self.index=np.flatnonzero(self.ok)
        self.centers=m.ANGLES[self.ok]
        self.h=csr_matrix(self.average(self.centers[:,None],m.PHI[None,:]))
        self.h2=self.h.multiply(self.h).tocsr()
        self.visible=(self.h>0).astype(float).tocsr()
        self.expected=np.ravel(self.visible.sum(axis=1))/m.N
    def average(self,c,phase):
        return sum(self.light(c,phase+v*self.dt/self.period) for v in SUB)/len(SUB)

def read(r,g):
    with np.load(archive.fetch.folder(r.kic)/f'q{r.quarter:02d}.npz') as f:
        t=f['TIME']+(2454833.-2457000.)
        x=np.column_stack([f[v].astype(float) for v in ('PDCSAP_FLUX','SAP_FLUX')])
        ok=(f['SAP_QUALITY']==0)&np.isfinite(t)&np.isfinite(x).all(axis=1)
        for p in m.MASK[m.MASK.tic==g.p.tic].itertuples():
            phase=(t-(p.pl_tranmid-2457000.))/p.pl_orbper
            ok&=abs((phase+.25)%.5-.25)*p.pl_orbper>clear(p,r.exposure_days)
        if ok.sum()<500:return None
        index=f['CADENCENO']-f['CADENCENO'][0]
        half=int(np.ceil(max(1.,5*g.duration)/2/r.exposure_days))
        flux=(x[ok]/np.median(x[ok],axis=0)-1.)*1.e6
        return dict(q=r.quarter,index=index[ok],half=half,flux=flux,phase=g.phase(t[ok]),
                    dil=np.array([1.,r.crowding]),dt=r.exposure_days)

def measure(frame,g,j,size):
    ii=frame['index']
    x=frame['flux'].copy()
    if size:
        dose=g.average(m.ANGLES[j],frame['phase'])
        x+=dose[:,None]*frame['dil']*size
    a=np.full((ii[-1]+1,2),np.nan)
    a[ii]=x
    half=frame['half']
    res=x-pd.DataFrame(a).rolling(2*half+1,center=True,min_periods=max(12,half//5)).median().to_numpy()[ii]
    limit=6*1.4826*np.nanmedian(abs(res-np.nanmedian(res,axis=0)),axis=0)
    res=np.clip(res,-limit,limit)
    keep=np.isfinite(res).all(axis=1)
    k=np.minimum(m.N-1,(frame['phase'][keep]*m.N).astype(int))
    n=np.bincount(k,minlength=m.N)
    y=np.column_stack([np.bincount(k,weights=v,minlength=m.N) for v in res[keep].T])
    if (n>0).sum()<100 or np.linalg.cond(m.B.T@(n[:,None]*m.B))>1.e9:
        return np.full((len(m.ANGLES),2),np.nan)
    return g.solve(n,y)[0]

def estimate(g,frames,j,size,case,kind):
    a=np.array([measure(v,g,j,size) for v in frames])
    d,z=table(g,a)
    r=d.iloc[j]
    rank=m.test_rank(z,j,g.p.tic)
    result=dict(planet=g.p.pl_name,j=j,case=case,kind=kind,ppm=size,n=int(r.n),
                positive=int(r.positive),score=r.score,median_ppm=r.median_ppm,sap_ppm=r.sap_ppm,
                rank=rank,adjusted=min(1.,rank*5.) if np.isfinite(rank) else np.nan,
                passes=r.n>=6 and r.eligible and r.score>0 and r.sap_ppm>0 and rank<=.01)
    return result,[dict(planet=g.p.pl_name,quarter=v['q'],rows=len(v['index']),ppm=a[b,j,0],
                         aperture=a[b,j,1],z=z[b,j]) for b,v in enumerate(frames)]

def save(file,rows):
    pd.DataFrame(rows).to_csv(HERE/file,index=False,float_format='%.12g')

def main():
    verify()
    files=pd.read_csv(HERE/'manifest.csv')
    output=[];sectors=[];controls=[];clock=[]
    for r in archive.targets().itertuples():
        p=m.CAT.iloc[r.code]
        data=files[files.kic==r.kepid].sort_values('quarter')
        assert p.pl_name==r.planet and np.ptp(data.exposure_days.to_numpy())<1.e-6
        g=Integrated(p,data.exposure_days.median())
        g.ok.setflags(write=False)
        frames=[f for row in data.itertuples() if (f:=read(row,g)) is not None]
        t=np.array([2454953.,2456424.,2458325.,2460940.])
        pred=p.pl_tranmid+np.rint((t-p.pl_tranmid)/p.pl_orbper)*p.pl_orbper
        residual=m.wrap((pred-2454833.-r.koi_time0bk)/r.koi_period)*r.koi_period
        alt=p.pl_orbsmax*149597870700./(695700000.*p.st_rad)
        margin=(abs((m.ANGLES[r.j]+.25)%.5-.25)*g.period-g.duration/2-clear(p,g.dt))*1440
        clock.append(dict(planet=r.planet,clearance_minutes=margin,adopted_aR=p.aR,from_AU_aR=alt,adopted_hours=g.duration*24,
                  from_AU_hours=24*p.pl_orbper*np.arcsin(1/alt)/np.pi,koi_period=r.koi_period,
                  adopted_period=p.pl_orbper,**{f'timing_offset_{int(b)}_hours':24*e for b,e in zip(t,residual)}))
        info,logs=estimate(g,frames,r.j,0.,'measured','forecast')
        output.append(info);sectors.extend(logs)
        save('observed.csv',output);save('quarters.csv',sectors);save('clocks.csv',clock)
        print(info,flush=True)
        for name,value in [('10ppm',10),('30ppm',30),('TESS',r.median_ppm)]:
            controls.append(estimate(g,frames,r.j,value,name,'forecast')[0])
            js=g.index[np.linspace(0,len(g.index),min(60,len(g.index)),endpoint=False,dtype=int)]
            for j in js:
                controls.append(estimate(g,frames,j,value,name,'grid')[0])
            save('injected.csv',controls)
        print(r.planet,len(controls),flush=True)
    d=pd.DataFrame(controls)
    sums=d.groupby(['planet','case','kind'],sort=False).agg(added_ppm=('ppm','median'),
          trials=('j','size'),passed=('passes','sum'),median_ppm=('median_ppm','median')).reset_index()
    save('sensitivity.csv',sums)
    verify()
if __name__=='__main__':main()
