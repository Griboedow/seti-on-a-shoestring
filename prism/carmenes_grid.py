"""Convert CARMENES orders to the shared wavelength grid and test the frame controls."""
from carmenes_times import *
import confirm
from confirm import cs,frames
from scipy.ndimage import gaussian_filter1d
SAME=cs.st.WAVE
GRIDS={'stellar':(5380.,5420.),'oxygen':(6867.,6888.)}

def sample(f,b,waves):
    # The CARACAL wavelength is a topocentric vacuum wavelength. An approaching
    # observatory requires an increase in wavelength to recover the barycentric grid.
    w=cs.air(2997924580./(f['WAVE'].data*(1.+b/cs.C)))
    flux=f['SPEC'].data
    sig=f['SIG'].data
    y=np.full(len(waves),np.nan)
    dist=np.zeros(len(y))
    for a,z,s in zip(w,flux,sig):
        if not (a[-1]>waves[0] and a[0]<waves[-1]):continue
        assert np.all(np.diff(a)>0)
        valid=np.isfinite(z)&np.isfinite(s)&(s>0)
        if valid.mean()<.2:continue
        scale=np.nanmedian(z[valid])
        if scale<=0:continue
        # Favour the center of the order. A gap in one order may be filled by its neighbour.
        i=np.flatnonzero((waves>a[0])&(waves<a[-1]))
        pix=np.interp(waves[i],a,np.arange(len(a)))
        support=np.minimum(pix,len(a)-1-pix)
        trial=np.interp(waves[i],a,np.where(valid,z/scale,np.nan))
        use=(support>dist[i])&np.isfinite(trial)
        y[i[use]]=trial[use]
        dist[i[use]]=support[use]
    return y

def colours(z):
    use=np.isfinite(z)&(z!=0.)&cs.st.MASK
    return [float(use[(SAME>=lo)&(SAME<=hi)].mean()) for lo,hi in [(5200,5750),(6000,6800)]]

def extract():
    d=pd.read_csv(ROOT/'carmenes_timing.csv')
    d['accepted']=False
    d['coverage_blue']=d['coverage_red']=np.nan
    ctrl={k:[] for k in GRIDS}
    grids={k:lo*np.exp(np.arange(-frames.PAD,round(cs.C*np.log(hi/lo))+frames.PAD)/cs.C)
           for k,(lo,hi) in GRIDS.items()}
    y=[]
    selected=[]
    with zipfile.ZipFile(ARCHIVE) as z:
        for i in d.sort_values(['night','snr','mjd'],ascending=[True,False,True]).drop_duplicates('night').index:
            row=d.loc[i]
            with fits.open(io.BytesIO(z.read(row.file))) as f:
                vals=sample(f,row.berv,SAME)
                vals[SAME<5200]=np.nan
                coverage=colours(vals)
                d.loc[i,['coverage_blue','coverage_red']]=coverage
                if min(coverage)<.5:continue
                d.loc[i,'accepted']=True
                selected.append(i)
                y.append(vals.astype('f4'))
                for k,grid in grids.items():
                    ctrl[k].append(sample(f,row.berv,grid))
    d.to_csv(ROOT/'carmenes_selection.csv',index=False)
    m=d.loc[selected].reset_index(drop=True)
    y=np.array(y)
    assert len(m)>=30 and m.night.is_unique and np.all(np.diff(m.bjd)>0)
    assert (m.table_row>=0).all() and (abs(m.berv_residual_m_s)<.1).all()
    np.savez_compressed(SCR/'carmenes_grid.npz',y=y,**ctrl)
    return m,y,{k:np.array(v) for k,v in ctrl.items()}

def diagnostic(m,ctrl):
    rows=[]
    for name,y in ctrl.items():
        ok=np.isfinite(y)&(y>0)
        use=ok.mean(axis=1)>.96
        f=[]
        for a,b in zip(y[use],ok[use]):
            x=np.arange(len(a))
            vals=np.interp(x,x[b],a[b])
            vals=np.clip(vals/np.median(vals),.02,1.5)
            f.append(vals-gaussian_filter1d(vals,24.))
        assert len(f)>=15
        score=frames.alignment(np.array(f),m.berv.to_numpy()[use])
        val=dict(zip(frames.GRID,score))
        rows.append(dict(band=name,n=len(f),best=frames.GRID[score.argmax()],peak=score.max(),
                    reversed=val[-1.],fixed=val[0.],earth=val[1.]))
    d=pd.DataFrame(rows)
    print(d.to_string(index=False),flush=True)
    d.to_csv(ROOT/'carmenes_frames.csv',index=False)
    assert d.iloc[0].fixed>d.iloc[0].earth and d.iloc[1].earth>d.iloc[1].fixed

def registration(y):
    _,h=cs.st.load(cs.st.data_for(STAR,'early'))
    rows=[]
    for lo,hi in [(5360,5730),(6010,6240),(6350,6440),(6630,6780)]:
        use=(SAME>=lo)&(SAME<=hi)
        def norm(y):
            z=y[:,use]
            z=z/np.nanmedian(z,axis=1)[:,None]
            f=pd.DataFrame(z).median(axis=0).interpolate(limit_direction='both').to_numpy()
            return f-gaussian_filter1d(f,18.)
        a=norm(h)
        b=norm(y)
        ix=np.arange(100,len(a)-100)
        offset=np.arange(-90,91)
        match=np.array([np.corrcoef(a[ix],b[ix+j])[0,1] for j in offset])
        j=match.argmax()
        assert 0<j<len(match)-1
        left,center,right=match[j-1:j+2]
        sub=offset[j]+.5*(right-left)/(2*center-left-right)
        rows.append(dict(start_A=lo,end_A=hi,integer_kms=offset[j],refined_kms=sub,
            peak=match[j],zero=match[90],plus83=match[173],minus83=match[7]))
    d=pd.DataFrame(rows)
    print(d.to_string(index=False),flush=True)
    d.to_csv(ROOT/'carmenes_match.csv',index=False)
    assert (abs(d.refined_kms)<1.).all()

if __name__=='__main__':
    m,y,ctrl=extract()
    print(len(m),m[['snr','coverage_blue','coverage_red']].describe().round(3))
    diagnostic(m,ctrl)
    registration(y)
    print('Frame checks passed')
