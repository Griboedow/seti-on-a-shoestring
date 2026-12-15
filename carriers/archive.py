"""Read the local reduced survey and calibrate drift orientation off target."""
from dataclasses import dataclass
import json
import numpy as np
import pandas as pd
from catalogue import NET,ROOT
from ephemeris import SCANS,ORBITS

# Underlying 2017 data product. The hit list stores integer Hz and 6-place rates.
CHANNEL=np.array([2.835503418452676,2.7939677238464355])
DT=51/CHANNEL
GRID=CHANNEL/(16*DT)


def mode(d):
    p=np.asarray(d,dtype=float)[...,None]
    return np.argmin(abs(p-GRID*np.rint(p/GRID)),axis=-1)


def band(f):
    return ((f>=1.10e9)&(f<1.90e9)&((f<1.20e9)|(f>=1.35e9)))


def nearest(f,x):
    if not len(f):return np.full_like(np.asarray(x),np.inf,dtype=float)
    j=np.searchsorted(f,x)
    return np.minimum(abs(f[np.maximum(j-1,0)]-x),abs(f[np.minimum(j,len(f)-1)]-x))


@dataclass
class Hits:
    row: np.ndarray
    f: np.ndarray
    d: np.ndarray
    sn: np.ndarray
    full: np.ndarray

    def parts(self,i):
        return dict(row=int(self.row[i]),hz=int(self.f[i]),rate=float(self.d[i]),snr=float(self.sn[i]))


class Archive:
    def __init__(self):
        blocks=pd.read_csv(NET/'blocks.csv')
        end=SCANS.stop.max()
        assert end==28858709
        self.f=np.empty(end,np.int32)
        self.d=np.empty(end,np.float32)
        self.sn=np.empty(end,np.float32)
        i=0
        for b in blocks.itertuples():
            with np.load(NET/'reduced'/b.block) as z:
                assert int(z['start'])==i==b.first_row
                assert z['sha256'].item()==b.record_sha256
                sl=slice(i,i+b.rows)
                self.f[sl],self.d[sl],self.sn[sl]=z['freq'],z['drift'],z['snr']
                i+=b.rows
        assert i==end

    def scan(self,i):
        r=SCANS.iloc[i]
        rows=np.arange(r.start,r.stop)
        j=rows[np.argsort(self.f[rows],kind='stable')]
        f=self.f[j].astype(float)
        take=j[band(f)&(self.sn[j]>=20)&(self.d[j]!=0)]
        return Hits(take,self.f[take].astype(float),self.d[take].astype(float),
                    self.sn[take].astype(float),f)


def orientation(archive):
    # This independent calibration uses no primary pointing at an orbital-test star.
    # Ask if similar nonzero slopes predict frequency changes with either sign.
    tests=[]
    grid={}
    m=SCANS[SCANS.on&~SCANS.name.isin(ORBITS.name)]
    for (run,name),g in m.groupby(['run','name']):
        ix=g.sort_values('mjd').index
        for ia,ib in zip(ix[:-1],ix[1:]):
            dt=(SCANS.mjd.iloc[ib]-SCANS.mjd.iloc[ia])*86400
            if dt<500 or dt>900:continue
            a,b=archive.scan(ia),archive.scan(ib)
            if min(len(a.f),len(b.f))<2:continue
            unique,n=np.unique(a.d,return_counts=True)
            for d,c in zip(unique,n):
                grid[float(d)]=grid.get(float(d),0)+int(c)
            def sparse(h):
                gap=np.diff(h.f)
                return (abs(h.d)>.04)&(np.r_[np.inf,gap]>1000)&(np.r_[gap,np.inf]>1000)
            i=np.flatnonzero(sparse(a))
            j=np.flatnonzero(sparse(b))
            if not len(i) or not len(j):continue
            for sign in [1,-1]:
                pred=a.f[i]+sign*a.d[i]*dt
                place=np.searchsorted(b.f[j],pred)
                for side in [0,-1]:
                    at=place+side
                    inside=(at>=0)&(at<len(j))
                    u=i[inside]
                    v=j[at[inside]]
                    resid=b.f[v]-a.f[u]-sign*(a.d[u]+b.d[v])*dt/2
                    ok=(abs(resid)<=15)&(abs(a.d[u]-b.d[v])<=.025+.065*abs(a.d[u]))
                    for ii,jj,r in zip(u[ok],v[ok],resid[ok]):
                        tests.append(dict(run=run,star=name,first=ia,second=ib,sign=sign,
                                          f1=a.f[ii],f2=b.f[jj],d1=a.d[ii],d2=b.d[jj],
                                          dt=dt,residual=r))
    z=pd.DataFrame(tests)
    z['above_smear']=abs(z.d1)>.167
    agg=z.groupby(['run','star','first','second','sign']).agg(
        pairs=('residual','size'),above_smear=('above_smear','sum'),
        median_residual=('residual','median'),example_f1=('f1','first'),example_f2=('f2','first'))
    agg.to_csv(ROOT/'orientation.csv',float_format='%.10g')
    lines=np.array(sorted(grid))
    gr=mode(lines)
    ids=np.rint(lines/GRID[gr]).astype(int)
    index=pd.DataFrame(dict(slope=lines,mode=gr,step=ids,n=[grid[x] for x in lines]))
    index.to_csv(ROOT/'grid.csv',index=False,float_format='%.9g')
    stats=dict(channel_hz=CHANNEL.tolist(),seconds_per_spectrum=DT.tolist(),ideal_step=GRID.tolist(),
               measured_rate_count=len(lines),min_rate=lines.min(),max_rate=lines.max(),
               max_step_error=float(np.max(abs(lines-ids*GRID[gr]))),
               excluded_stars=sorted(ORBITS.name.unique().tolist()))
    for sign,key in [(1,'forward'),(-1,'reverse')]:
        u=z[z.sign==sign]
        stats[key]=dict(pairs=len(u),stars=u.star.nunique(),above_smear=int((abs(u.d1)>.167).sum()))
    assert stats['max_step_error']<6e-7
    (ROOT/'orientation.json').write_text(json.dumps(stats,indent=2)+'\n')
    print(stats)


if __name__=='__main__':
    orientation(Archive())
