"""Gaia-only sample, youth veto and time-symmetric search for fast flybys."""
from pathlib import Path
import io
import hashlib
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from astrometry import SESSION, SCR, HERE, optical_sample

# ICRS Cartesian to Galactic Cartesian, row vectors transform by @ ROT.T.
ROT = np.array([[-.0548755604,-.8734370902,-.4838350155],
                [ .4941094279,-.4448296300, .7469822445],
                [-.8676661490,-.1980763734, .4559837762]])
PC_PER_KYR=0.001022712165              # per km/s
VLO,VHI=15.,120.
BLO,BHI=.35,1.5
TLO,THI=15.,150.
MINTHE=0.1
MIN_FRAC=.90
DRAWS=128

def youth_coords():
    """SPYGLASS-IV candidate lists, using only position and loose distance/G cuts."""
    tables=[]
    for num in (1,4):
        path=SCR/f'spyglass{num}.tsv'
        if not path.exists():
            q={'-source':f'J/ApJ/954/134/table{num}','-out':'Gaia,RA_ICRS,DE_ICRS,Dist,Gmag',
               '-out.max':'unlimited','Dist':'<210','Gmag':'<17'}
            resp=SESSION.get('https://vizier.cfa.harvard.edu/viz-bin/asu-tsv',params=q,timeout=(20,125))
            resp.raise_for_status()
            if b'RA_ICRS' not in resp.content or b'#INFO\tError=' in resp.content:
                raise ValueError(resp.text[-1000:])
            path.write_bytes(resp.content)
        txt='\n'.join(l for l in path.read_text().splitlines() if l.strip() and not l.startswith('#'))
        tables.append(pd.read_csv(io.StringIO(txt),sep='\t',skiprows=[1,2]))
    ys=pd.concat(tables,ignore_index=True)
    return unit(ys.RA_ICRS,ys.DE_ICRS)[0]

def unit(ra,dec):
    ra,dec=np.deg2rad(np.asarray(ra)),np.deg2rad(np.asarray(dec))
    c,s,C,S=np.cos(ra),np.sin(ra),np.cos(dec),np.sin(dec)
    return (np.column_stack([c*C,s*C,S]),np.column_stack([-s,c,np.zeros_like(c)]),
            np.column_stack([-c*S,-s*S,C]))

def reference_vectors(df):
    u,e,n=unit(df.ra,df.dec)
    p=df.plx.to_numpy()
    pos=u*(1000/p)[:,None]
    vel=u*df.radial_velocity.to_numpy()[:,None]+(4.74047046/p)[:,None]*(
        e*df.pmra.to_numpy()[:,None]+n*df.pmdec.to_numpy()[:,None])
    return pos,vel

def clean(df):
    df=df.copy()
    raw=len(df)
    df['plx']=df.parallax-df.tentative_parallax_bias
    df['dist']=1000/df.plx
    df['mg']=df.phot_g_mean_mag-5*np.log10(df.dist)+5
    df['proxy']=df.phot_g_mean_mag-1.6*df.bp_rp
    assert (df.ref_epoch==2017.5).all()
    good=(df.dist<=160)&(df.rv_invalid_reason==0)&(df.radial_velocity_origin=='all_source_rvs')
    good&=(df.fraction_double_lined.fillna(0)<.1)&(~df.rv_assumed_sb2.fillna(False))
    good&=(df.phot_bp_mean_flux_over_error>30)&(df.phot_rp_mean_flux_over_error>30)
    good&=(df.mg>1.5+2.5*df.bp_rp)&(df.mg<2.8+4.4*df.bp_rp)
    df=df.loc[good].copy()
    narrow=np.arange(.6,3.41,.05)
    bins=pd.cut(df.bp_rp,narrow,include_lowest=True)
    loci=df.groupby(bins,observed=False).mg.median().interpolate().bfill()
    df['cmd']=df.mg-np.interp(df.bp_rp,(narrow[:-1]+narrow[1:])/2,loci)
    df=df.loc[df.cmd.between(-.50,.75)].copy()
    ncmd=len(df)
    pos,vel=reference_vectors(df)
    galvel=vel@ROT.T+np.array([11.1,12.24,7.25])
    df['lsr']=np.linalg.norm(galvel,axis=1)
    df['absw']=abs(galvel[:,2])
    u,e,n=unit(df.ra,df.dec)
    pos16=u-(1.5*np.pi/648000000.)*(e*df.pmra.to_numpy()[:,None]+n*df.pmdec.to_numpy()[:,None])
    young=cKDTree(youth_coords()).query(pos16)[0]<np.deg2rad(1/3600)
    # Six-dimensional ellipsoid, requiring at least three other nearby co-movers.
    pv=np.column_stack([pos/12.,vel/4.])
    crowded=cKDTree(pv).query_ball_point(pv,1.,return_length=True)>=4
    keep=~(young|crowded)
    print(dict(optical=raw,main_sequence=ncmd,spyglass=int(young.sum()),
               dense_6d=int(crowded.sum()),retained=int(keep.sum())),flush=True)
    return df.loc[keep].reset_index(drop=True)

def impact(delta,velocity):
    speed=np.linalg.norm(velocity,axis=-1)
    t=-np.sum(delta*velocity,axis=-1)/np.maximum(speed**2,1.e-20)/PC_PER_KYR
    b=np.linalg.norm(delta+velocity*(t*PC_PER_KYR)[...,None],axis=-1)
    return t,b,speed

def lightcone(pi,pj,vi,vj):
    # Evaluate both positions at the mean emission epoch of a pair observed in 2010.5.
    offset=.5*(np.linalg.norm(pi,axis=-1)-np.linalg.norm(pj,axis=-1))*.00326156
    d=(pi-pj)+PC_PER_KYR*((vi+vj)*offset[...,None]-.007*(vi-vj))
    return d,vi-vj

def cut(t,b,v):
    return (abs(t)>=TLO)&(abs(t)<=THI)&(b>=BLO)&(b<=BHI)&(v>=VLO)&(v<=VHI)

def possible_pairs(df):
    pos,vel=reference_vectors(df)
    mask_distance=[]
    step=(THI-TLO)/5.
    radius=np.hypot(BHI,.5*step*VHI*PC_PER_KYR)+.10
    # Stars with implausibly extreme measured velocities get no special treatment.
    # The 0.1 pc guard also covers differential light travel across each trial pair.
    for sign in (-1,1):
        for slot in range(5):
            mid=sign*(TLO+step*(slot+.5))
            ij=cKDTree(pos+vel*mid*PC_PER_KYR).query_pairs(radius,output_type='ndarray')
            i,j=ij.T
            d,v=lightcone(pos[i],pos[j],vel[i],vel[j])
            t,b,s=impact(d,v)
            sample=cut(t,b,s)&(np.sign(t)==sign)&(np.minimum(4,np.floor((abs(t)-TLO)/step))==slot)
            mask_distance.append(pd.DataFrame(dict(i=i[sample],j=j[sample],t=t[sample],b=b[sample],v=s[sample])))
    pairs=pd.concat(mask_distance,ignore_index=True)
    assert not pairs.duplicated(['i','j']).any()
    u=unit(df.ra,df.dec)[0]
    pairs['angle']=np.rad2deg(2*np.arcsin(np.linalg.norm(u[pairs.i]-u[pairs.j],axis=1)/2))
    return pairs.loc[pairs.angle>=MINTHE].reset_index(drop=True)

def errors(df):
    errors=df[['parallax_error','pmra_error','pmdec_error']].to_numpy()*1.25
    covs=np.zeros((len(df),3,3))
    covs[:,0,1]=df.parallax_pmra_corr
    covs[:,0,2]=df.parallax_pmdec_corr
    covs[:,1,2]=df.pmra_pmdec_corr
    covs=covs+np.transpose(covs,(0,2,1))+np.eye(3)[None,:,:]
    covs*=errors[:,:,None]*errors[:,None,:]
    covs+=np.diag([.01**2,.01**2,.01**2])
    return np.linalg.cholesky(covs)

def samples(df,pairs):
    """Common Gaussian draws approximate the membership probability, avoiding per-pair shot noise."""
    rng=np.random.default_rng(81519)
    z=rng.standard_normal((2,4,DRAWS//2))
    z=np.concatenate((z,-z),axis=2)
    u,e,n=unit(df.ra,df.dec)
    rv_error=np.hypot(df.radial_velocity_error.to_numpy(),.5)
    L=errors(df)
    params=df[['plx','pmra','pmdec','radial_velocity']].to_numpy()
    def vary(ix,r):
        dp,da,dd=np.moveaxis(L[ix]@z[r,:3,:],1,0)
        plx,da,dd=(arr[:,None]+err for arr,err in zip(params[ix,:3].T,[dp,da,dd]))
        rv=params[ix,3,None]+rv_error[ix,None]*z[r,3]
        pos=u[ix,None,:]*(1000/plx)[:,:,None]
        vel=u[ix,None,:]*rv[:,:,None]+(4.74047046/plx)[:,:,None]*(
            e[ix,None,:]*da[:,:,None]+n[ix,None,:]*dd[:,:,None])
        return pos,vel
    pieces=[]
    for start in range(0,len(pairs),1024):
        q=pairs.iloc[start:start+1024]
        pi,vi=vary(q.i.to_numpy(),0)
        pj,vj=vary(q.j.to_numpy(),1)
        t,b,v=impact(*lightcone(pi,pj,vi,vj))
        valid=cut(t,b,v)&(np.sign(t)==np.sign(q.t.to_numpy()[:,None]))
        pieces.append(pd.DataFrame(dict(reliability=valid.mean(axis=1),time_sd=t.std(axis=1),impact_sd=b.std(axis=1))))
    return pd.concat([pairs,pd.concat(pieces,ignore_index=True)],axis=1)

def disjoint(df,pairs):
    i,j=pairs.i.to_numpy(),pairs.j.to_numpy()
    sid=df.source_id.to_numpy()
    order=np.array([int.from_bytes(hashlib.sha256(f'{a}-{b}'.encode()).digest()[:8],'big')
                    for a,b in zip(sid[i],sid[j])],dtype=np.uint64)
    taken=np.zeros(len(df),bool)
    keep=[]
    for k in order.argsort():
        if not (taken[i[k]] or taken[j[k]]):
            taken[i[k]]=taken[j[k]]=True
            keep.append(k)
    x=pairs.iloc[keep].reset_index(drop=True)
    assert len(np.unique(x[['i','j']]))==2*len(x)
    return x

def construct(data,save=False):
    df=clean(data)
    pairs=possible_pairs(df)
    print('nominal',len(pairs),flush=True)
    trials=samples(df,pairs)
    robust=trials[trials.reliability>=MIN_FRAC].copy()
    chosen=disjoint(df,robust)
    print('robust',len(robust),'disjoint',len(chosen),'past',(chosen.t<0).sum(),'future',(chosen.t>0).sum(),flush=True)
    if save:
        df.to_parquet(SCR/'stars.parquet',index=False)
        trials.to_parquet(SCR/'trials.parquet',index=False)
        chosen.to_parquet(SCR/'chosen.parquet',index=False)
    return df,chosen

if __name__=='__main__':
    construct(optical_sample(),save=True)
