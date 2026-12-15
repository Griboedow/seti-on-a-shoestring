"""Reduce raw data to calibrated, phase-differenced products. Then score the fixed tests."""
import json
import sys
import numpy as np
from parkes import ROOT,CACHE,ROWS,N,REST,C,read,write,digest,lock,localpath

CENTRES=np.array([0,*[s*k for k in (8,12,16,20,24) for s in (-1,1)]],dtype=float)
# All six PSRPARAM tables give this F0. Use the nominal pulse longitude bin width.
PITCH=1000/(2.197424522481*128)
GAIN=.05


def locked():
    lock()
    manifest=json.loads((ROOT/"test_lock.json").read_bytes())
    for name,value in manifest.items():
        assert digest((ROOT/name).read_bytes().replace(b"\r\n",b"\n"))==value


def fold(r):
    # Units cancel in the ratio. Offsets cancel in every phase difference.
    x=np.zeros((ROWS,N,128),dtype=float)
    for j in range(ROWS):
        w=np.fromfile(localpath(r,j,"weight"),dtype=">f4")
        assert np.all(w==1),"Unexpected flags, report before continuing"
        for p in (0,1):
            scale=np.fromfile(localpath(r,j,"scale"+str(p)),dtype=">f4")
            raw=np.fromfile(localpath(r,j,"power"+str(p)),dtype=">i2").reshape(N,128)
            assert np.all(np.isfinite(scale)&(scale>0)) and np.all(raw.min(1)!=raw.max(1))
            x[j]+=scale[:,None]*(raw-raw.mean(axis=-1,keepdims=True))
    f=float(r["first_mhz"])+np.arange(N)/2048
    v=45.+float(r["correction_kms"])+(1-f/REST)*C
    gatefit=x.mean(axis=0)[(abs(v)>=8)&(abs(v)<=30)].mean(axis=0)
    idx=int(np.argmax(sum(np.roll(gatefit,-k) for k in range(4))))
    x=np.roll(x,-idx,axis=-1)
    x-=x[:,:,4:].mean(axis=2,keepdims=True)
    pulse=x[:,:,:4].mean(axis=2)
    other=x[:,:,64:68].mean(axis=2)*124/120
    side=(abs(v)>=8)&(abs(v)<=20)
    model=np.column_stack([np.ones(N),v])
    projector=np.linalg.pinv(model[side])
    mean=x.mean(axis=0)
    coefficients=projector@mean[side]
    seed=coefficients[0]
    base=model@coefficients
    norm=base[:,:4].mean(axis=1)
    assert np.min(norm)>0
    bp=(pulse[:,side]@projector.T)
    halfbp=(other[:,side]@projector.T)
    err=(pulse-bp@model.T)/norm
    halferr=(other-halfbp@model.T)/norm
    amplitude,control,profiles=[],[],[]
    for centre in CENTRES:
        q=v-centre
        g=np.exp(-np.log(2)*q*q)*(abs(q)<=4)
        weight=g/(g@g)
        amplitude.append(err@weight)
        control.append(halferr@weight)
        profiles.append(weight@((mean-base)/norm[:,None]))
    return dict(v=v,gate=idx,profile=seed/seed[:4].mean(),gain_profiles=np.stack(profiles),
                seed=bp[:,0]/bp[:,0].mean(),spectrum=1+err.mean(axis=0),
                continuum=bp[:,0].mean(),off_spectrum=halferr.mean(axis=0),
                gain=np.array(amplitude).T,comparison=np.array(control).T)


def collect(records):
    items=[fold(r) for r in records]
    return {k:np.stack([item[k] for item in items]) for k in items[0]}


def sem(x):
    return float(np.std(x.reshape(-1,8).mean(axis=1),ddof=1)/np.sqrt(x.size/8))


def estimate(profile,excess):
    derivative=(np.roll(profile,-1)-np.roll(profile,1))/(2*PITCH)
    design=np.column_stack([profile,-derivative])[:4]
    fit=np.linalg.lstsq(design,excess[:,:4].T,rcond=None)[0]
    return fit[0],fit[1]/GAIN


def reduce(data,index,group):
    gain=data["gain"][index]
    other=data["comparison"][index]
    p=data["profile"][index].mean(axis=0)
    e=data["gain_profiles"][index].mean(axis=0)
    amp,dt=estimate(p,e)
    val=gain.mean((0,1))
    alt=other.mean((0,1))
    sm=sem(gain[:,:,0])
    noise=np.std(val[1:],ddof=1)
    threshold=3*max(sm,noise)
    return dict(group=group,files=len(gain),rows=len(gain)*ROWS,excess=val[0],
                group_se=sm,control_sd=noise,threshold=threshold,half_cycle=alt[0],
                early=gain[:,:ROWS//2,0].mean(),late=gain[:,ROWS//2:,0].mean(),
                profile_scale=amp[0],delay_linear_ms=dt[0],delay_control_sd_ms=np.std(dt[1:],ddof=1),
                profile_control_sd=np.std(amp[1:],ddof=1))


def toggle(data,index,group,m=0.):
    # A row-aligned injection in extraction space. The continuum estimate and excess both change.
    clock=(-1.)**np.arange(ROWS)
    seed=data["seed"][index]+m*clock
    line=data["gain"][index].copy()
    line[:,:,0]+=GAIN*m*clock
    sign=np.where(seed@clock>=0,1.,-1.)
    pattern=sign[:,None]*clock[None,:]
    value=(pattern[:,:,None]*line).mean((0,1))
    broadband=np.mean(pattern*seed)
    half=np.mean(pattern*data["comparison"][index,:,0])
    scatter=np.std(value[1:],ddof=1)
    sm=sem(pattern*line[:,:,0])
    threshold=3*max(sm,scatter)
    return dict(group=group,injection=m,seed_fitted=broadband,predicted=GAIN*broadband,
                recovered=value[0],half_cycle=half,block_se=sm,control_sd=scatter,
                threshold=threshold,seed_required=threshold/GAIN,
                signs="".join("+" if s>0 else "-" for s in sign))


def summarize(data,records):
    groups={"A":[0,1]}
    if len(records)==6:
        groups.update(B=[2,3],C=[4,5],BC=[2,3,4,5],ABC=list(range(6)))
    rows=[reduce(data,ix,name) for name,ix in groups.items()]
    checks=[]
    for group,idx in groups.items():
        for j,c in enumerate(CENTRES):
            checks.append(dict(group=group,offset_kms=c,excess=data["gain"][idx,:,j].mean(),
                               half_cycle=data["comparison"][idx,:,j].mean()))
    scans=[]
    for j,r in enumerate(records):
        scans.append(dict(id=r["id"],epoch=r["epoch"],start_bin=data["gate"][j],
                          continuum=data["continuum"][j],**reduce(data,[j],r["id"])))
    toggles=[]
    if len(records)==6:
        for m in (0.,.01,.1,1.):
            for name in ("B","C","BC"):
                toggles.append(toggle(data,groups[name],name,m))
    return {"gains.csv":rows,"controls.csv":checks,"scans.csv":scans,"modulation.csv":toggles}


if __name__=="__main__":
    locked()
    records=read("observations.csv")
    pilot="--pilot" in sys.argv
    if pilot:
        records=records[:2]
    data=collect(records)
    tables=summarize(data,records)
    for name,table in tables.items():
        if name=="gains.csv":
            for row in table:
                print(row)
        if not pilot:
            write(name,table)
    if not pilot:
        np.savez_compressed(ROOT/"folds.npz",**data)
