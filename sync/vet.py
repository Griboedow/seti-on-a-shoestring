"""Independent follow-up of strong coincidences, best pair and out-of-window control."""
import io,time,hashlib
import numpy as np
import pandas as pd
from scipy.optimize import differential_evolution
from astropy.io import fits
from archive import ROOT,CACHE,load,products,BUCKET,client,main as acquire
from inference import data
from predict import direction,AS
from detect import valid,floors


def cases():
    a=data('discovery');b=data('holdout')
    a=a[a.usable].copy()
    a['u']=(a.pos_time-a.tc)/a.sigma_d
    rank=pd.read_csv(ROOT/'pair_rank.csv')
    top=rank.sort_values('pair_score',ascending=False).iloc[0]
    high=a[(abs(a.u)<=2)&(a.pos_score>=8)].sort_values('pos_score',ascending=False).copy()
    high['selection']='A within two errors'
    out=a[abs(a.u)>3].sort_values('pos_score',ascending=False).head(1).copy()
    out['selection']='A outside window'
    x=a[(a.TICID==top.TICID)&(a.sector==top.A_sector)].copy()
    x['selection']='Best pair A'
    y=b[(b.TICID==top.TICID)&(b.sector==top.sector)].copy()
    y['selection']='Best pair B'
    y['u']=top.z_transfer
    q=pd.concat([high,out,x,y],ignore_index=True)
    q=q.drop_duplicates(['TICID','sector']).reset_index(drop=True)
    return q


def plan(q):
    exclude=set(pd.read_csv(ROOT/'forecast.csv').TICID)
    allrows=[]
    for r in q.itertuples():
        s=pd.read_csv(CACHE/f'sector_{r.sector:03}.csv',comment='#')
        s=s[(s.Camera==r.Camera)&(s.CCD==r.CCD)&s.Tmag.between(6,14)&~s.TICID.isin(exclude)].copy()
        s['arcmin']=np.linalg.norm(direction(s.RA,s.Dec)-direction([r.RA],[r.Dec]),axis=1)/(60*AS)
        s=s[s.arcmin>=2.].nsmallest(8,'arcmin').copy()
        s['sector']=r.sector
        s['target']=r.TICID
        allrows.append(s)
    c=pd.concat(allrows,ignore_index=True)
    c.to_csv(ROOT/'controls_plan.csv',index=False,float_format='%.10g')
    return c


def cross_identifiers(q):
    ids=','.join("'TIC "+str(t)+"'" for t in sorted(q.TICID.unique()))
    query=f"""SELECT i.id,b.main_id,b.otype,b.sp_type,b.sp_bibcode,b.ra,b.dec,b.plx_value,b.plx_err
    FROM ident AS i JOIN basic AS b ON i.oidref=b.oid WHERE i.id IN ({ids})"""
    path=ROOT/'identities.csv'
    if not path.exists():
        r=client().get('https://simbad.cfa.harvard.edu/simbad/sim-tap/sync',
                       params={'request':'doQuery','lang':'adql','format':'csv','query':query},timeout=40)
        r.raise_for_status()
        assert 'main_id' in r.text
        pd.read_csv(io.BytesIO(r.content)).sort_values('id').to_csv(path,index=False)


def profile(kind,dt,shift,scale):
    if kind=='box':
        return np.maximum(0.,np.minimum(dt+1,shift+scale/2)-np.maximum(dt-1,shift-scale/2))/2.
    # Davenport et al. (2014), equations 1 and 4, integrated over 120 seconds.
    # Use the exact antiderivative of each piece with the constant matched at 0.
    def primitive(t):
        rise=np.clip(t,-1,0)
        fall=np.maximum(t,0)
        return (rise+1.941*rise**2/2-.175*rise**3/3-2.246*rise**4/4-1.125*rise**5/5
                -.6890*np.expm1(-1.6*fall)/1.6-.3030*np.expm1(-.2783*fall)/.2783)
    return .5*scale*(primitive((dt+1-shift)/scale)-primitive((dt-1-shift)/scale))


def fit_shape(dt,flux,kind,exposure_s=120.):
    def model(theta):
        factor=120./exposure_s
        shape=profile(kind,dt*factor,theta[0]*factor,theta[1]*factor)
        M=np.column_stack([np.ones(len(dt)),dt,shape])
        coeff=np.linalg.lstsq(M,flux,rcond=None)[0]
        if coeff[-1]<0:
            coeff[:2]=np.linalg.lstsq(M[:,:2],flux,rcond=None)[0]
            coeff[-1]=0.
        fitted=M@coeff
        return float(np.sum((flux-fitted)**2)),fitted,coeff
    result=differential_evolution(lambda z:model(z)[0],[(-10.,10.),(.5,30.)],seed=3414,
                                  tol=1e-8,polish=True,popsize=10,maxiter=100)
    rss,fitted,coef=model(result.x)
    return {kind+'_rss':rss,kind+'_shift_min':result.x[0],kind+'_scale_min':result.x[1],
            kind+'_height':coef[-1]},fitted


def event_ranges(cad,center,m):
    i=np.where(cad==center)[0]
    if not len(i):return None
    j=int(i[0]);h=m//2
    whole=np.arange(j-h-9,j+h+10)
    if whole.min()<0 or whole.max()>=len(cad):return None
    if not np.all(np.diff(cad[whole])==1):return None
    return np.arange(j-h,j+h+1),np.r_[j-h-9:j-h-1,j+h+2:j+h+10]


def same_cadence(d,center,m,start,end):
    ok=valid(d,start,end)
    if ok.sum()<100:return {}
    idx=event_ranges(d['cad'],center,m)
    if idx is None or not ok[np.concatenate(idx)].all():return {}
    core,side=idx
    noise=floors(d,ok)
    out={}
    for k in ['pdc','sap','background','cx','cy']:
        mid=d[k][core]
        y=d[k][side]
        s=max(noise[k],np.sqrt(.5*(np.var(y[:8],ddof=1)+np.var(y[8:],ddof=1))))
        out[k+'_z']=(mid.mean()-y.mean())/(s*np.sqrt(1./m+1./16))
    return out


def pixel_test(r):
    # The archived TPF is used only for the small descriptive follow-up set.
    store=CACHE/f'pixels_{r.TICID}_{r.sector}.npz'
    if not store.exists():
        urls=sorted((name,size) for name,size in products(r.TICID,r.sector) if name.endswith('-s_tp.fits'))
        if not urls:return None,None
        key,size=urls[-1]
        if size>125000000:return None,None
        response=client().get(BUCKET+key,timeout=140)
        response.raise_for_status()
        assert len(response.content)==size
        with fits.open(io.BytesIO(response.content),memmap=False) as ff:
            a,b=ff[0].header,ff[1].data
            assert a['TICID']==r.TICID and a['SECTOR']==r.sector
            cad=b['CADENCENO'].astype('i8')
            core,side=event_ranges(cad,r.pos_cadence,int(r.pos_m))
            allrows=np.r_[core,side]
            assert (b['QUALITY'][allrows]==0).all()
            assert np.max(abs(b['TIME'][core].astype(float)-r.pos_time))<.004
            ap=(ff[2].data&2)>0
            values=b['FLUX'][allrows].astype('f8')
            unc=b['FLUX_ERR'][allrows].astype('f8')
            np.savez_compressed(store,flux=values,err=unc,ap=ap,url=BUCKET+key,size=size,
                                sha256=hashlib.sha256(response.content).hexdigest())
        time.sleep(.25)
    with np.load(store) as z:
        flux=z['flux']
        unc=z['err']
        m=int(r.pos_m)
        ap=z['ap']
        base=np.mean(flux[m:],axis=0)
        delta=np.mean(flux[:m],axis=0)-base
        formal=np.sqrt(np.sum(unc[m:]**2,axis=0)/16**2+np.sum(unc[:m]**2,axis=0)/m**2)
        ok=np.isfinite(base+delta+formal)
        use=ok&ap
        h,w=base.shape
        y,x=np.indices((h,w))
        signed=delta[use]
        calm=np.maximum(base[use],0.)
        corr=np.dot(signed,calm)/(np.linalg.norm(signed)*np.linalg.norm(calm))
        def centre(weights):
            return np.array([np.sum(t[use]*weights)/np.sum(weights) for t in [x,y]])
        offset=float(np.linalg.norm(centre(signed)-centre(calm))) if signed.sum()>0 else np.nan
        # A signed difference centroid is unstable at low S/N and is reported
        # as a diagnostic only. The brightest excess pixel is less model dependent.
        peak=int(np.argmax(np.where(ok,delta,-np.inf)))
        positive=np.where(ok,np.maximum(delta,0),0.)
        sn=delta[use].sum()/np.sqrt(np.sum(formal[use]**2))
        summary=dict(tpf_size=int(z['size']),tpf_sha256=str(z['sha256']),tpf_url=str(z['url']),
                     pixel_cosine=corr,difference_centroid_pixels=offset,
                     max_pixel_in_aperture=bool(ap.ravel()[peak]),aperture_signal=delta[use].sum(),
                     fraction_positive_in_aperture=positive[use].sum()/positive.sum(),sum_formal_sn=sn,
                     n_aperture_pixels=int(use.sum()))
        vals=pd.DataFrame(dict(TICID=r.TICID,sector=r.sector,x=x.ravel(),y=y.ravel(),aperture=ap.ravel(),
                               quiet=base.ravel(),delta=delta.ravel(),formal_sigma=formal.ravel()))
    return summary,vals


def main():
    q=cases()
    c=plan(q)
    cross_identifiers(q)
    acquire('controls')
    meta=pd.read_csv(ROOT/'manifest_controls.csv')
    controls=c.merge(meta[['TICID','sector','status']],on=['TICID','sector'])
    result=[];friends=[];images=[];cuts=[]
    for r in q.itertuples():
        tic,sec=r.TICID,r.sector
        d=load(tic,sec)
        ok=valid(d,r.start,r.end)
        ix=ok&(abs(d['time']-r.pos_time)<=45/1440.)
        dt=(d['time'][ix]-r.pos_time)*1440.
        y=(d['pdc'][ix]-r.pdc_med)/r.pdc_noise
        star=dict(TICID=tic,sector=sec,selection=r.selection,grb_burst=r.grb_burst,
                  peak_btjd=r.pos_time,cadence=int(r.pos_cadence),m=int(r.pos_m),
                  score=r.pos_score,u=r.u,other_8=int(r.pos_other_8),bp_rp=r.bp_rp,
                  pdc_relative_amplitude=r.pos_pdc_height/r.pdc_med,n_local=len(dt))
        curves=dict(TICID=tic,sector=sec,minutes=dt,flux_noise_units=y)
        for k in ['box','flare']:
            pars,fitted=fit_shape(dt,y,k)
            star.update(pars)
            curves[k]=fitted
        star['box_over_flare_rss']=star['box_rss']/star['flare_rss']
        cuts.append(pd.DataFrame(curves))
        around=controls[(controls.target==tic)&(controls.sector==sec)&(controls.status=='ok')]
        vals=[]
        for rr in around.itertuples():
            v=same_cadence(load(rr.TICID,sec),int(r.pos_cadence),int(r.pos_m),r.start,r.end)
            if not v:continue
            vals.append(v)
            friends.append(dict(target=tic,sector=sec,comparison=rr.TICID,arcmin=rr.arcmin,**v))
        star['valid_controls']=len(vals)
        if vals:
            star['max_neighbor_pdc_z']=max(v['pdc_z'] for v in vals)
            star['max_neighbor_joint_z']=max(min(v['pdc_z'],v['sap_z']) for v in vals)
        info,img=pixel_test(r)
        if info is not None:
            images.append(img)
            star.update(info)
        result.append(star)
        print(tic,sec,star['selection'],'RSS ratio',round(star['box_over_flare_rss'],3),
              'neighbors',len(vals),'TPF',star.get('tpf_size',0),flush=True)
    for name,tab in [('vetting',pd.DataFrame(result)),('neighbors',pd.DataFrame(friends)),
                     ('pixel_differences',pd.concat(images)),('local_profiles',pd.concat(cuts))]:
        tab.to_csv(ROOT/(name+'.csv'),index=False,float_format='%.12g')


if __name__=='__main__':main()
