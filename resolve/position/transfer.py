"""Use empirical offsets on the field as absolute-position alternatives for B."""
from measure import ROOT, np, fits, pd, fetch, store, B
from shape import read, design_grid, PROJECT, FB
from motion import Moving


def transfer():
    h,ix,X,quiet,half,pix,cnt,col,companion,records,pixels=read()
    fold=ix*8//len(h)
    coord=records[['x','y','index']].to_numpy()
    grid=design_grid(h,ix,X,quiet,fold)
    fit=Moving(pix,col,'sum551',companion(),X,quiet,half,grid,coord,ix,fold)
    known=pd.read_csv(ROOT.parent/'host/motion.csv').iloc[0]
    np.testing.assert_allclose(fit.score[0],known.actual,atol=1.e-8)
    with fits.open(fetch()[0]) as hd:
        raw=hd[1].data
        med=np.array([np.median(raw[key][ix].astype(float)) for key in ['POS_CORR1','POS_CORR2']])
    target=pd.read_csv(ROOT/'binary.csv')
    xy=target.loc[(target.release=='DR4')&(target.source_id==B),['x','y']].to_numpy()[0]+med
    old=pd.read_csv(PROJECT/'halo/blend.csv',dtype={'prf':str}).groupby('prf').first()
    offsets=pd.read_csv(ROOT/'offsets.csv',dtype={'prf':str})
    atmosphere=pix/pix.sum(axis=1,keepdims=True)
    records=[]
    for prf,stars in offsets[offsets.accepted].groupby('prf'):
        ref=old.loc[prf,['x_median','y_median']].to_numpy(float)+np.array([-2.48,2.18])/3.97
        centers=stars[['dx','dy']].to_numpy()
        placements=[('uncorrected',np.zeros(2)),('median',np.median(centers,axis=0)),
                    ('near',np.median(centers[stars.radius.to_numpy()<=250],axis=0))]
        for k,r in enumerate(stars.itertuples()):
            loo=np.median(np.delete(centers,k,axis=0),axis=0)
            placements.append((str(r.epic),centers[k],np.linalg.norm(centers[k]-loo),r.radius))
        for site,shift,*extra in placements:
            center=xy+shift
            dx,dy=center-ref
            prof=companion(prf,dx,dy)
            neg=-np.minimum((atmosphere-FB*prof)/(1-FB),0).sum(axis=1)
            records.append(dict(prf=prf,site=site,bx=center[0],by=center[1],delta_x=dx,delta_y=dy,
                    loo=extra[0] if extra else np.nan,radius=extra[1] if extra else np.nan,
                    negative=(neg>0).mean(),mass99=np.quantile(neg,.99),**fit.compare(prof)))
    report=pd.DataFrame(records)
    store(report,'comparison')
    print(report[report.site=='median'][['prf','bx','by','delta_x','delta_y','q01_B','power','expect_B','negative','mass99']].round(5).to_string(index=False))
    result=[]
    for key,d in report[report.loo.notna()].groupby('prf'):
        result.append(dict(prf=key,stars=len(d),near=sum(d.radius<=250),median_loo=d.loo.median(),
                           max_loo=d.loo.max(),power_min=d.power.min(),low=d.expect_B.min(),
                           high=d.expect_B.max(),min_q01=d.q01_B.min(),mismatches=d.mismatch.sum(),
                           passed=len(d)>=20 and d.mismatch.mean()>=.9))
    summary=pd.DataFrame(result)
    print(summary.round(6).to_string(index=False))
    store(summary,'summary')


if __name__=='__main__':
    transfer()
