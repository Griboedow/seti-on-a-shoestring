"""Inspect the catalogue veto with a fixed sky track and an independent straight track."""
from align import ROOT,SCR,sky,np,pd,sys,json,save
from coverage import files
from retrieve import get,loaded,digest
from score import Spectrum,scale,normalize
import time

def rows():
    m=sky.scans()
    target=int(pd.read_csv(ROOT/'matches.csv').scan.item())
    refs=json.loads((sky.CACHE/'references.json').read_text())[str(target)]
    assert len(refs)==10 and set([target]+refs).isdisjoint(pd.read_csv(ROOT/'archive.csv').scan)
    return m.loc[[target]+refs]

def fetch():
    out=[]
    base=pd.read_csv(ROOT/'matches.csv').hz.item()
    for r in rows().itertuples():
        match=[x for x in files(r.name) if abs(x['mjd']-r.mjd)*86400.<=1.1]
        assert len(match)==1
        data=dict(key=f'trace_{r.Index}',scan=r.Index,log_mjd=r.mjd,target_hz=base,**match[0])
        meta=get(data)
        out.append({**data,**meta})
    save(pd.DataFrame(out),'trace_files.csv')

def trajectory(t,star,origin,hit):
    n=sky.xyz([star.RArad],[star.DErad])[0]
    east=sky.xyz([star.RArad+90.],[0.])[0]
    mu=sky.MAS*(star.pmRA*east+star.pmDE*np.cross(n,east))
    p=sky.get_body_barycentric_posvel('earth',t)[0].xyz.to_value(sky.u.au).T
    direction=sky.unit(n+(t.tt.jyear-1991.25)[:,None]*mu-star.Plx*sky.MAS*p)
    return (hit.hz+(t.mjd-origin.mjd)*86400.*hit.drift,hit.hz*sky.factors(t,direction)[0]/origin.B)

def evaluate():
    hit=pd.read_csv(ROOT/'matches.csv').iloc[0]
    origin=pd.read_csv(sky.CACHE/'geometry.csv').set_index('scan').loc[int(hit.scan)]
    star=sky.catalog().loc[int(hit.hip)]
    rng=np.random.default_rng(905022)
    choices=np.arange(1000.,150000.,10.)
    control=rng.choice(np.r_[-choices,choices],4095,replace=False)
    grid=np.arange(-250.,251.)
    records=[]
    profile=[]
    for r in pd.read_csv(ROOT/'trace_files.csv').itertuples():
        meta,f,p=loaded(r.key)
        assert meta['sha256_power']==r.sha256_power==digest(p)
        step=-1.e6*r.foff
        t=sky.Time(r.tstart+(np.arange(r.nt)+.5)*r.tsamp/86400.,format='mjd',scale='utc',location=sky.GBT)
        norm=normalize(p.astype(float))
        for name,path in zip(['straight','sky'],trajectory(t,star,origin,hit)):
            s=Spectrum(norm,0.,step,np.ones(len(p)),r.tsamp)
            x=(path[:,None]+np.r_[grid,control]-f[0])/s.step
            j=np.floor(x).astype('i4')
            a=np.arange(len(p))[:,None]
            y=np.clip(norm[a,j]*(1.+j-x)+norm[a,j+1]*(x-j),-8.,8.)
            main=y[:,:len(grid)].mean(0)
            ref=y[:,len(grid):].mean(0)
            c,w=scale(ref)
            z=(main-c)/w
            i=len(grid)//2
            prob=(1.+(ref>=main[i]).sum())/(1.+len(ref))
            left=i
            right=i
            while left>0 and z[left-1]>=.5*z[i]:left-=1
            while right+1<len(grid) and z[right+1]>=.5*z[i]:right+=1
            records.append(dict(scan=r.scan,source=r.source,track=name,z=z[i],rank=prob,
                  above_median=int((y[:,i]>0).sum()),peak_offset_hz=grid[z.argmax()],
                  peak_z=max(z),half_height_hz=right-left+1 if z[i]>=3 else np.nan,
                  repeats=bool(r.scan!=int(hit.scan) and prob*20.<=.05)))
            if r.scan==int(hit.scan):
                profile.extend(dict(track=name,offset_hz=dx,z=dz) for dx,dz in zip(grid,z))
    table=pd.DataFrame(records)
    save(table,'trace.csv')
    save(pd.DataFrame(profile),'line.csv')
    print(table.round(4).to_string(index=False))

if __name__=='__main__':
    if '--fetch' in sys.argv:fetch()
    else:evaluate()
