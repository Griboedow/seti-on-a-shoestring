"""Group-held-out scan-angle test and per-CCD checks of the faint component."""
from dimming import *
from scipy.stats import rankdata
import itertools

def angle(x):
    return float(np.degrees(np.angle(np.nanmean(np.exp(1j*np.deg2rad(x)))))%360.)

def delta(x):
    return (x+90)%180-90

def orient(x):
    x=np.asarray(x)
    return float((x[0]+np.median(delta(x-x[0])))%180)

def measurements(k,a):
    ast=get(k,'EPOCH_ASTROMETRY')
    ccd=get(k,'EPOCH_PHOTOMETRY_CCD')
    print(k,'astrometry',hashlib.sha256(ast.read_bytes()).hexdigest(),'CCD',hashlib.sha256(ccd.read_bytes()).hexdigest())
    data=fits.getdata(ast,1)
    f=fits.getdata(ccd,1)
    z=pd.DataFrame([np.array(row,dtype=float) for row in f['af_flux']]).to_numpy()
    z=1-z/np.nanmedian(z,axis=0)
    epoch=fits.getdata(get(k),1)
    out=[]
    for r in a.itertuples():
        i=np.flatnonzero(data['transit_id']==r.transit_id)
        j=np.flatnonzero(f['transit_id']==r.transit_id)[0]
        u=np.flatnonzero(epoch['transit_id']==r.transit_id)[0]
        theta=np.nan
        if len(i):
            assert len(i)==1
            q=data[i[0]]
            ang=np.asarray(q['scan_pos_angle'],dtype=float)
            if np.isfinite(ang).any():theta=angle(ang)
        y=z[j]
        flags=np.array(f[j]['phot_ccd_proc_flags'],dtype=int)
        af=flags[1:10]
        extra={}
        for band,flag in zip(['bp','rp'],flags[10:12]):
            orig=epoch[band+'_flux'].astype(float)
            scale=np.nanmedian(orig[orig>0])
            extra[band+'_ppm']=(1-orig[u]/scale)*1.e6
            extra[band+'_err_ppm']=epoch[band+'_flux_error'][u]/scale*1.e6
            extra[band+'_flags']=int(flag)
        clean=(af&255)==0
        out.append(dict(star=k,transit_id=r.transit_id,angle=theta,source_angle=k,
               below_median=int((y>0).sum()),n_finite=int(np.isfinite(y).sum()),rejected=int(((af&128)>0).sum()),
               unflagged_ppm=np.nanmedian(y[clean])*1.e6 if np.isfinite(y[clean]).any() else np.nan,
               **{f'af_{j+1}_ppm':v*1.e6 for j,v in enumerate(y)},**extra))
    return a.merge(pd.DataFrame(out),on=['star','transit_id'],validate='one_to_one')

def predict(a):
    g=pd.factorize(a.group,sort=True)[0]
    y=a.deficit_ppm.to_numpy()
    t=a.angle.to_numpy()%180
    centers=a.groupby('group').angle.apply(orient).to_numpy()
    groups=np.unique(g)
    assert np.array_equal(groups,np.arange(len(groups)))
    # Test 1. Compute the acute orientation difference using one datum per group.
    fcent=a[a.faint].groupby('group').angle.apply(orient).to_numpy()
    assert len(fcent)==2
    sep=abs(delta(fcent[0]-fcent[1]))
    pairs=np.array([abs(delta(u-v)) for u,v in itertools.combinations(centers,2)])
    print('outlier angles',fcent,'difference',sep,'pairs <=',int((pairs<=sep).sum()),'of',len(pairs))
    pd.DataFrame(dict(orientation_1=[fcent[0]],orientation_2=[fcent[1]],acute_difference=[sep],
                      at_most=[int((pairs<=sep).sum())],total=[len(pairs)])).to_csv(ROOT/'alignment.csv',index=False)
    # Test 2. Carry the within-group angular offsets with each group.
    close=g[:,None]==g[None,:]
    inner=delta(t-centers[g])
    rng=np.random.default_rng(625421222)
    grid=np.vstack((centers,np.array([rng.permutation(centers) for _ in range(9999)])))
    def normrank(A):
        z=rankdata(A,axis=-1)
        z=z-z.mean(axis=-1,keepdims=True)
        return z/np.linalg.norm(z,axis=-1,keepdims=True)
    records=[]
    for name,Y in [('signed',y),('absolute',np.abs(y))]:
        rho=[]
        reference=np.array([np.median(Y[~row]) for row in close])
        for lo in range(0,len(grid),100):
            pos=grid[lo:lo+100,g]+inner[None,:]
            distance=abs(delta(pos[:,None,:]-pos[:,:,None]))
            distance[:,close]=np.inf
            which=np.argpartition(distance,4,axis=2)[:,:,:5]
            pred=np.median(Y[which],axis=2)
            rho.extend((normrank(pred)*normrank(Y)).sum(axis=-1))
            if lo==0:
                a['pred_'+name]=pred[0]
                mae=np.median(abs(pred[0]-Y))
        rho=np.array(rho)
        records.append(dict(response=name,n=len(Y),rho=rho[0],at_least=int((rho>=rho[0]-1.e-12).sum()),
            trials=len(rho),rank=(rho>=rho[0]-1.e-12).mean(),median_error=mae,
            constant_error=np.median(abs(reference-Y)),random_rho=np.median(rho[1:])))
    q=pd.DataFrame(records)
    print(q.round(5).to_string(index=False))
    q.to_csv(ROOT/'transfer.csv',index=False,float_format='%.10g')
    return a

def main():
    visits=pd.read_csv(ROOT/'visits.csv')
    data={k:measurements(k,visits[visits.star==k]) for k in IDS}
    A,B=data['A'],data['B']
    idx=np.argmin(abs(A.bkjd.to_numpy()[None,:]-B.bkjd.to_numpy()[:,None]),axis=1)
    ok=B.angle.isna()&(B.other_dt_s<120)&np.isfinite(A.angle.to_numpy()[idx])
    B.loc[ok,'angle']=A.angle.to_numpy()[idx[ok]]
    B.loc[ok,'source_angle']='A'
    print('missing/substituted',B.angle.isna().sum(),ok.sum())
    assert np.isfinite(B.angle[B.faint]).all()
    # Tangent-plane offset of B from A at the DR4 catalogue epoch, in arcseconds.
    da=(234.27627912099547-234.27554810217075)*3600*np.cos(np.deg2rad(-19.143))
    dd=(-19.143578321506954+19.142973564135147)*3600
    ang=np.deg2rad(B.angle)
    B['along_arcsec']=da*np.sin(ang)+dd*np.cos(ang)
    B['across_arcsec']=da*np.cos(ang)-dd*np.sin(ang)
    B['blended_proxy_ppm']=FB*B.deficit_ppm
    B['total_ppm']=((A.g_flux.median()+B.g_flux.median())-(B.g_flux+A.g_flux.to_numpy()[idx]))/(A.g_flux.median()+B.g_flux.median())*1.e6
    B.loc[B.other_dt_s>=120,'total_ppm']=np.nan
    test=predict(B[np.isfinite(B.angle)].copy())
    for k in ['pred_signed','pred_absolute']:
        B[k]=test[k]
    print(B[B.faint|B.bright][['bkjd','angle','along_arcsec','across_arcsec','deficit_ppm','unflagged_ppm','other_ppm','total_ppm','bp_ppm','rp_ppm']].round(4).to_string(index=False))
    pd.concat([A,B],ignore_index=True).to_csv(ROOT/'geometry.csv',index=False,float_format='%.14g')
if __name__=='__main__':main()
