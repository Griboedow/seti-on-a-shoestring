"""Inject measured shapes of stars near the same fractional pixel coordinates as B."""
from measure import ROOT, np, fits, pd, fetch, store, B, get
from shape import read, design_grid, verify, FB
from motion import Moving
from scipy.spatial import cKDTree


def choices():
    offsets=pd.read_csv(ROOT/'offsets.csv')
    stars=pd.read_csv(ROOT/'stars.csv')
    target=pd.read_csv(ROOT/'binary.csv')
    b=target[(target.release=='DR4')&(target.source_id==B)].iloc[0]
    accepted=offsets.query("prf == 'linear' and accepted")
    stars=stars[stars.epic.isin(accepted.epic)].copy()
    for axis in ['x','y']:
        difference=stars[axis+'0']-b[axis]
        stars['move_'+axis]=-difference.round().astype(int)
        stars['delta_'+axis]=difference-difference.round()
    stars['distance']=np.hypot(stars.delta_x,stars.delta_y)
    return stars[stars.distance<=.25].sort_values('distance')


def footprints(star,x,y,pointing):
    path=get(star.epic)
    verify(path,star.sha256)
    with fits.open(path) as hd:
        data=hd[1].data
        yy,xx=np.nonzero((hd[2].data&1)>0)
        obs=np.column_stack([data['POS_CORR1'],data['POS_CORR2']]).astype(float)
        light=data['FLUX'][:,yy,xx].astype(float)
        valid=((data['QUALITY']==0)&np.isfinite(obs).all(1)&np.isfinite(light).all(1)&
               (light.sum(1)>0))
        light=np.maximum(0,light[valid])
        norm=light/light.sum(1,keepdims=True)
        dist,idx=cKDTree(obs[valid]).query(pointing,k=15)
        illum=np.median(norm[idx],axis=1)
        illum/=illum.sum(axis=1,keepdims=True)
    loc={(a+star.move_x,b+star.move_y):k for k,(a,b) in enumerate(zip(xx,yy))}
    mapping=np.array([loc.get((a,b),-1) for a,b in zip(x,y)])
    image=illum[:,np.maximum(0,mapping)]
    mask=mapping>=0
    image[:,~mask]=0
    return mask,image,dist


def main():
    h,ix,X,quiet,half,pix,cnt,col,companion,records,pixels=read()
    fold=ix*8//len(h)
    coord=records[['x','y','index']].to_numpy()
    grid=design_grid(h,ix,X,quiet,fold)
    ref=companion()
    with fits.open(fetch()[0]) as hd:
        y,x=np.nonzero((hd[2].data&1)>0)
        pointing=np.column_stack([hd[1].data[k][ix] for k in ['POS_CORR1','POS_CORR2']])
    out=[]
    for star in choices().itertuples():
        mask,light,dist=footprints(star,x,y,pointing)
        # Excluded pixels contribute to the total used only for injection scaling.
        # Mark them as hidden in the selection matrix, just like detector column 550.
        tr=Moving(pix,np.where(mask,col,550),'sum551',ref,X,quiet,half,grid,coord,ix,fold)
        for label,model in [('nominal',ref),('donor',light),('reduced',light*.9)]:
            out.append(dict(epic=star.epic,kp=star.kp,dx=star.delta_x,dy=star.delta_y,
                    pixels=sum(mask&(col!=550)),retained=np.median(light.sum(axis=1)),
                    nearest=np.median(dist[:,0]),last95=np.quantile(dist[:,-1],.95),
                    scenario=label,**tr.compare(model)))
    df=pd.DataFrame(out)
    df['sensitive']=(df.power>=.8)&(df.false_A<=.05)&(df.zero<=.05)
    store(df,'donors')
    print(df.query("scenario=='donor'")[['epic','dx','dy','pixels','actual','expect_B','power','q01_B','mismatch']].round(4).to_string(index=False))
    print(df.groupby('scenario')[['sensitive','mismatch','supports']].sum())

if __name__=='__main__':
    main()
