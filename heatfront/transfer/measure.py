"""Measure and simulate relative outburst centroids in paired TESS archives."""
import hashlib
from pathlib import Path
import sys

from astropy.io import fits
from astropy.wcs import WCS
import numpy as np
import pandas as pd

PROJECT=Path(__file__).resolve().parents[2]
sys.path[:0]=[str(PROJECT/"quality512"),str(PROJECT/"heatfront"/"flares")]
from fetch import targets,local
from extract import baseline,groups,mad

N=1000
TARGET={388857263:"Proxima",160329609:"AP Col",123480394:"SCR J0740"}


class Visit:
    def __init__(self,row,quality_zero=False):
        self.row=row
        self.step=row.cadence
        file=local(row)
        assert hashlib.sha256(file.read_bytes()).hexdigest()==row.sha256
        with fits.open(file) as h:
            assert h[0].header["TICID"]==row.archive_tic and h[0].header["SECTOR"]==row.sector
            d=h[1].data
            a=h[2].header
            J=WCS(a,naxis=2).celestial.pixel_scale_matrix*3600
            ev,V=np.linalg.eigh(J.T@J)
            self.axis=V[:,0]*np.sign(V[1,0])
            self.ratio=np.sqrt(ev[1]/ev[0])
            self.crowd=h[1].header["CROWDSAP"]
            self.center=np.array([a[f"CRPIX{k}"]-1+a[f"CRVAL{k}P"] for k in (1,2)])
            self.ccd=h[0].header["CCD"]
            self.camera=h[0].header["CAMERA"]
            t=d["TIME"].astype(float)
            self.flag=d["QUALITY"]
            x=np.column_stack([d[k].astype(float) for k in
                ("SAP_FLUX","PDCSAP_FLUX","MOM_CENTR1","MOM_CENTR2","POS_CORR1","POS_CORR2","SAP_BKG")])
            use=(self.flag==0)|((self.flag==512)&(not quality_zero))
            use&=np.isfinite(t)&np.all(np.isfinite(x[:,:6]),axis=1)&(x[:,0]>0)
            if self.step==120:
                use&=x[:,1]>0
            self.t=t[use]
            self.data=x[use]
            self.flag=self.flag[use]
        assert np.all(np.diff(self.t)>0)

    def starts(self):
        flux=self.data[:,:2]
        dt=(self.t-self.t[0])*86400
        y=flux/baseline(self.t,flux,15)-1
        above=(y>np.maximum(.01,5*mad(y))).all(axis=1)
        idx=np.flatnonzero(above[:-1]&above[1:]&(np.diff(dt)<132))
        return self.t[groups(dt,idx)]

    def window(self,start,corrected=True):
        a,b=np.searchsorted(self.t,[start-1/24,start+1/24])
        dt=1440*(self.t[a:b]-start)
        base=(dt<-5)|(dt>30)
        keep=(dt>-1)&(dt<9)
        if keep.sum()!=600//self.step or base.sum()<1800//self.step:
            return
        assert np.max(abs(60*dt[keep]-(np.arange(keep.sum())+.5)*self.step+60))<2
        f=self.data[a:b]
        p=f[:,2:4]-self.center-corrected*f[:,4:6]
        y=np.column_stack((f[:,0],p*f[:,0,None]))
        design=np.column_stack((np.ones(len(dt)),dt))
        coef=np.linalg.lstsq(design[base],y[base],rcond=None)[0]
        expected=design[keep]@coef
        extra=y[keep]-expected
        mean=coef[0,1:]/coef[0,0]
        # Shift the origin to the local mean-light centroid.
        extra[:,1:]-=extra[:,:1]*mean
        return extra,expected[:,0],self.flag[a:b][keep]

    def real(self,starts,corrected=True):
        rows=[]
        for start in starts:
            win=self.window(start,corrected)
            if win is None:
                continue
            extra,base,flag=win
            signal=extra[:,0]
            if self.step==120 and np.min(signal[:2])<=0:
                continue
            weight=signal@signal
            point=signal@extra[:,1:]/weight
            rows.append(dict(start=start,profile=np.maximum(signal/base,0),
                             weight=weight,col=point[0],row=point[1],
                             peak=max(signal/base),flagged=int((flag==512).sum())))
        return rows

    def trials(self,starts,events,rng):
        # Quiet windows are independent of simulated location, shared across profiles.
        quiet=[]
        for t in self.t[::4]:
            if min(abs(t-starts))<30/1440:
                continue
            win=self.window(t)
            if win is None:
                continue
            extra,base,_=win
            if max(abs(extra[:,0]/base))<.01:
                quiet.append((extra,base))
        assert len(quiet)>=100
        noise=np.array([q[0] for q in quiet])
        base=np.array([q[1] for q in quiet])
        sums=np.zeros((N,2,2))
        weights=np.zeros(N)
        for event in events:
            ids=rng.integers(len(base),size=N)
            addition=base[ids]*event["profile"]
            excess=noise[ids,:,0]+addition
            numer=np.einsum("nk,nkj->nj",excess,noise[ids,:,1:])
            sums[:,0]+=numer
            sums[:,1]+=numer+np.sum(excess*addition,axis=1)[:,None]*self.axis*.15
            weights+=np.sum(excess**2,axis=1)
        centroids=sums/weights[:,None,None]
        lengths=np.linalg.norm(centroids,axis=2)
        hit=(centroids@self.axis)>np.cos(np.pi/6)*lengths
        return dict(quiet=len(quiet),trials=N,null_hits=hit[:,0].sum(),injected_hits=hit[:,1].sum(),
                    noise95=np.quantile(lengths[:,0],.95),
                    offset95=np.quantile(np.linalg.norm(centroids[:,1]-.15*self.axis,axis=1),.95))


def summary(visit,events,case):
    row=visit.row
    out=dict(name=TARGET[row.archive_tic],sector=row.sector,camera=visit.camera,ccd=visit.ccd,
             crowding=visit.crowd,axis_col=visit.axis[0],axis_row=visit.axis[1],
             scale_ratio=visit.ratio,case=case,events=len(events))
    if events:
        weights=np.array([e["weight"] for e in events])
        offsets=np.array([[e["col"],e["row"]] for e in events])
        v=np.average(offsets,weights=weights,axis=0)
        along=v@visit.axis
        across=v@np.array([-visit.axis[1],visit.axis[0]])
        out.update(col=v[0],row=v[1],length=np.linalg.norm(v),along=along,across=across,
                   angle=np.rad2deg(np.arctan2(across,along)),weight_max=max(weights)/sum(weights))
    return out


if __name__=="__main__":
    rng=np.random.default_rng(5153801)
    summary_rows=[]
    all_events=[]
    for _,fast,slow in targets():
        v=Visit(slow)
        t=v.starts()
        rows=v.real(t)
        out=summary(v,rows,"main")
        if rows:
            out.update(v.trials(t,rows,rng))
        summary_rows.append(out)
        k=np.argmax([r["weight"] for r in rows]) if rows else -1
        summary_rows.append(summary(v,[r for j,r in enumerate(rows) if j!=k],"omit_peak"))
        summary_rows.append(summary(v,v.real(t,False),"raw"))
        alt=Visit(slow,True)
        summary_rows.append(summary(alt,alt.real(alt.starts()),"zero"))
        f=Visit(fast)
        high=f.real([r["start"] for r in rows])
        # The fast product uses the same detector coordinates.
        assert v.ratio<1.01 or np.linalg.norm(f.axis-v.axis)<.05
        summary_rows.append(summary(f,high,"fast"))
        for tag,list_ in [("slow",rows),("fast",high)]:
            for e in list_:
                all_events.append(dict(name=out["name"],sector=out["sector"],cadence=tag,
                                       **{k:x for k,x in e.items() if k!="profile"}))
        print(out["name"],out["sector"],len(rows),out.get("angle"),flush=True)
    pd.DataFrame(summary_rows).to_csv("visits.csv",index=False,float_format="%.10g")
    pd.DataFrame(all_events).to_csv("events.csv",index=False,float_format="%.12g")
