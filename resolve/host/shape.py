"""Cross-fitted shape contrasts for the K2 pair, never using the bleed column as data."""
from pathlib import Path
import os
for key in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):
    os.environ[key]='1'
import hashlib
import sys
import requests
import pandas as pd
import numpy as np
from astropy.io import fits
from scipy.ndimage import map_coordinates, maximum_filter1d

HERE=Path(__file__).resolve().parent
PROJECT=HERE.parents[1]
sys.path.insert(0,str(PROJECT/'five/irregular'))
import study
from fetch import inputs,verify,CACHE

D=0.88
FB=1/(1+10**(.4*(12.684-9.562)))
PRF='https://mast.stsci.edu/api/v0.1/Download/file?uri=mast:Kepler/url/missions/kepler/fpc/prf/'
STEPS=np.r_[0,np.linspace(1,4307,512).round().astype(int)]


def fetch():
    digest,name=(PROJECT/'halo/prf.sha256').read_text().split()
    image,sha,url=next(inputs())
    paths=[CACHE/image,HERE/'scratch/prf.fits']
    for path,expected,uri in zip(paths,[sha,digest],[url,PRF+name]):
        if not path.exists():
            path.parent.mkdir(parents=True,exist_ok=True)
            resp=requests.get(uri,timeout=90)
            resp.raise_for_status()
            assert hashlib.sha256(resp.content).hexdigest()==expected
            path.write_bytes(resp.content)
        verify(path,expected)
    return paths


def read():
    path,prf=fetch()
    h,ix,design,*_=study.load(path,None,None)
    assert len(ix)==3790 and len(h)==4308
    quiet=maximum_filter1d(h,5,mode='constant')[ix]==0
    with fits.open(path) as hd:
        raw=hd[1].data
        pos=np.column_stack([raw['POS_CORR1'][ix],raw['POS_CORR2'][ix]]).astype(float)
        pos-=np.median(pos,axis=0)
        hdr=hd[1].header
        gain=hdr['GAIN']/(hdr['NUM_FRM']*hdr['INT_TIME'])
        mask=(hd[2].data&1)>0
        y,x=np.nonzero(mask)
        col=x+hdr['1CRV5P']
        row=y+hdr['2CRV5P']
        pix=raw['FLUX'][ix][:,mask].astype(float)
        cnt=raw['RAW_CNTS'][ix][:,mask].astype(float)*gain
        assert np.isfinite(pix).all() and (cnt>0).all()
        cnt-=np.median((cnt-pix)[quiet],axis=0)
        faint=np.median(pix[quiet],axis=0)
        far=(col!=550)&(faint<np.percentile(faint[col!=550],25))
        cnt-=np.median((cnt-pix)[:,far],axis=1)[:,None]
        cadence=raw['CADENCENO'][ix]
    half=ix>=len(h)//2
    with fits.open(prf) as hd:
        nodes=[1,4,5]
        mat=np.array([[hd[k].header['CRVAL1P'],hd[k].header['CRVAL2P'],1] for k in nodes])
        coeff=np.linalg.solve(mat.T,[550,231,1])
        patterns={str(k):hd[k].data.astype(float) for k in nodes}
        patterns['linear']=sum(w*patterns[str(k)] for w,k in zip(coeff,nodes))
    centres=pd.read_csv(PROJECT/'halo/blend.csv',dtype={'prf':str}).groupby('prf').first()

    def companion(key='linear',dx=0.,dy=0.):
        a=centres.loc[key]
        cx=a.x_median+pos[:,0]-2.48/3.97+dx
        cy=a.y_median+pos[:,1]+2.18/3.97+dy
        coord=[(v-t[:,None])*50+274.5 for v,t in [(y,cy),(x,cx)]]
        profile=np.maximum(map_coordinates(patterns[key],coord,order=1,mode='constant'),0)
        return profile/profile.sum(1,keepdims=True)
    records=pd.DataFrame(dict(index=ix,cadence=cadence,half=half.astype(int),quiet=quiet,
                              template=h[ix],x=pos[:,0],y=pos[:,1]))
    pixels=pd.DataFrame(dict(column=col,row=row,median=np.median(pix[quiet],axis=0),
                             high=pix.max(axis=0)))
    return h,ix,design,quiet,half,pix,cnt,col,companion,records,pixels


def transform(col,mode):
    include=col!=550
    if mode=='omit551':
        include &= col!=551
    merge={'sum551':[551],'sum_both':[549,551]}.get(mode,[])
    keep=include & ~np.isin(col,merge)
    M=np.column_stack([np.eye(len(col))[:,keep],*[(col==c)*1. for c in merge]])
    assert np.array_equal(M.sum(axis=1),include.astype(int))
    return M


def residual(X,y):
    q=study.projection(X)
    return y-q@(q.T@y)


def train(W,bwing,r,design,quiet,half,ridge):
    nuisance=bwing.sum(axis=1)
    derivative=(nuisance[:,None]*W-bwing)/r[:,None]
    weights=[]
    for target in [0,1]:
        train=quiet & (half!=target)
        resid=residual(design[train],W[train])
        S=resid.T@resid/train.sum()
        v=np.diag(S)
        reg=ridge*np.maximum(v,.01*np.median(v))
        direction=derivative[train].mean(axis=0)
        w=np.linalg.solve(S+np.diag(reg),direction)
        w/=direction@w
        weights.append(w)
    return np.array(weights)


def design_grid(h,ix,X,quiet,fold):
    # The actual statistic includes the known events. Placebo fits exclude them.
    boxes=h[(ix[:,None]-STEPS[None,:])%len(h)]
    shifted=boxes.copy()
    shifted[~quiet,1:]=0
    carrier=np.zeros_like(boxes)
    for k in np.unique(fold):
        m=fold==k
        carrier[m,0]=residual(X[m],boxes[m,0])
        train=m & quiet
        carrier[train,1:]=residual(X[train],boxes[train,1:])
    energy=(carrier*shifted).sum(axis=0)
    use=energy>=.6*energy[0]
    assert use[0] and use.sum()>=100
    return shifted[:,use],carrier[:,use],energy[use],STEPS[use]


class Test:
    def __init__(self,img,col,mode,ridge,reference,design,quiet,half,grid):
        self.mode=mode
        self.M=transform(col,mode)
        wing=img@self.M
        self.r=wing.sum(axis=1)/img.sum(axis=1)
        self.W=wing/wing.sum(axis=1,keepdims=True)
        self.X=design
        self.half=half
        self.w=train(self.W,reference@self.M,self.r,design,quiet,half,ridge)
        # Split training and inference. Observed score needs only normalized wings.
        self.applied=self.w[half.astype(int)]
        self.value=(self.W*self.applied).sum(axis=1)
        self.box,self.G,self.energy,self.steps=grid
        self.score=(self.value@self.G)/self.energy
        self.parts=np.array([(self.value[m]@self.G[m,0])/(self.G[m,0]@self.box[m,0])
                             for m in [~half,half]])
        self.i,self.j=np.nonzero(self.box)
        self.amt=self.box[self.i,self.j]*D

    def simulate(self,profile,f=FB):
        # Unit loss on A gives exactly the opposite shape response, scaled
        # by f/(1-f), up to the change in normalization of the surviving light.
        b=profile@self.M
        bmass=b.sum(axis=1)
        bdot=(b*self.applied).sum(axis=1)
        numerator=(bmass*self.value-bdot)
        def one(k,mass):
            delta=k*numerator[self.i]*self.amt/(self.r[self.i]-mass[self.i]*self.amt)
            weighted=delta*self.G[self.i,self.j]
            gain=np.bincount(self.j,weights=weighted,minlength=len(self.steps))/self.energy
            actual=self.j==0
            per=[weighted[actual&(self.half[self.i]==side)].sum()/
                 (self.G[self.half==side,0]@self.box[self.half==side,0]) for side in [0,1]]
            return gain,np.array(per)
        A,_=one(-f/(1-f),(self.r-f*bmass)/(1-f))
        B,halves=one(1,bmass)
        return A,B,halves

    def compare(self,profile,f=FB):
        A,B,halves=self.simulate(profile,f)
        null=self.score[1:]
        threshold=np.quantile(null,.99)
        a=null+A[1:]
        b=null+B[1:]
        lo,hi=np.quantile(b,[.01,.99])
        actual=self.score[0]
        power=np.mean(b>threshold)
        false=np.mean(a>threshold)
        zero=np.mean(null>threshold)
        sensitive=(power>=.8 and false<=.05 and zero<=.05)
        return dict(actual=actual,first=self.parts[0],last=self.parts[1],
                    expect_A=A[0],expect_B=B[0],expect_first=halves[0],expect_last=halves[1],
                    n=len(null),q99=threshold,q01_B=lo,q99_B=hi,
                    rank=(1+sum(null>=actual))/(1+len(null)),
                    rank_B=(1+sum(b<=actual))/(1+len(b)),
                    zero=zero,false_A=false,power=power,hits_B=sum(b>threshold),
                    mismatch=sensitive and actual<lo and np.all(self.parts<halves),
                    supports=sensitive and actual>threshold and np.all(self.parts>0) and lo<=actual<=hi)

    def drops(self,records,fold=None):
        measured=getattr(self,"centered",self.value)
        events=pd.read_csv(PROJECT/'smear/events.csv')
        if fold is None:
            fold=self.half
        masks=[fold==k for k in np.unique(fold)]
        with fits.open(CACHE/next(inputs())[0]) as hd:
            t=hd[1].data['TIME'][records['index'].to_numpy()].astype(float)
            dt=hd[1].header['TIMEDEL']
        rows=[]
        total=np.zeros(len(t))
        for rec in events.itertuples():
            u=t-rec.bkjd
            half=rec.duration_hours/48
            overlap=np.maximum(0,np.minimum(u+dt/2,half)-np.maximum(u-dt/2,-half))
            local=rec.depth_ppm*1.e-6*overlap/dt
            total+=local
            proj=np.zeros(len(t))
            for m in masks:
                proj[m]=residual(self.X[m],local[m])
            cross=proj@proj
            z=measured@proj
            g=self.G[:,0]-proj
            # Also fit the omitted event's depth separately from the other boxes.
            independent=g-(g@proj)/cross*proj
            rows.append(dict(event=rec.event,points=sum(local>0),contribution=z/self.energy[0],
                             omitted=(measured@g)/(g@g),
                             free_depth=(measured@independent)/(independent@independent)))
        np.testing.assert_allclose(total,self.box[:,0],atol=1.e-14)
        return pd.DataFrame(rows)


def save(frame,name):
    frame.to_csv(HERE/(name+'.csv'),index=False,float_format='%.13g')


def main():
    h,ix,X,quiet,half,pix,cnt,col,companion,records,pixels=read()
    grid=design_grid(h,ix,X,quiet,half)
    ref=companion()
    checks=[]
    for mode,img,ridge in [('pixels',pix,.01),('pixels',pix,.001),('pixels',pix,.1),
                           ('raw',cnt,.01),('sum551',pix,.01),('sum_both',pix,.01),('omit551',pix,.01)]:
        run=Test(img,col,mode,ridge,ref,X,quiet,half,grid)
        checks.append(dict(mode=mode,ridge=ridge,**run.compare(ref)))
        if mode=='pixels' and ridge==.01:
            primary=run
    table=pd.DataFrame(checks)
    print(table.round(4).to_string(index=False),flush=True)
    save(table,'scores')
    A,B,halves=primary.simulate(ref)
    save(pd.DataFrame(dict(shift=primary.steps,energy=primary.energy,observed=primary.score,
                            added_A=A,added_B=B)),'replays')
    records['shape']=primary.value
    records['template_residual']=primary.G[:,0]
    records['wing_fraction']=primary.r
    records['B_fraction']= (ref@primary.M).sum(axis=1)
    records['B_projection']= ((ref@primary.M)*primary.applied).sum(axis=1)
    save(records,'cadences')
    for k in [0,1]:
        pixels['weight_'+str(k)]=primary.M@primary.w[k]
    save(pixels,'pixels')
    save(primary.drops(records),'events')
    stress=[]
    for k in ['linear','1','4','5']:
        steps=[(0,0)]+[(s,0) for s in [-.3,-.15,.15,.3]]+[(0,s) for s in [-.3,-.15,.15,.3]]
        for x,y in steps:
            b=companion(k,x,y)
            for f in ([FB,.035,.08] if x==0 and y==0 else [FB]):
                stress.append(dict(prf=k,x=x,y=y,fraction=f,**primary.compare(b,f)))
    save(pd.DataFrame(stress),'response')
    print(pd.DataFrame(stress).groupby('prf')[['power','expect_B','mismatch','supports']].agg(['min','max']))

if __name__=='__main__':
    main()
