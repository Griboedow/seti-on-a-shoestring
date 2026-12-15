"""Paired W1 and W2 loss residuals under two fixed spectra."""
from get import ROOT
from measure import fits,data,pd,np,save

def loss(t,refs,idx,j):
    base=t.loc[idx,j]
    if not np.isfinite(base):
        return np.nan,0
    z=t.loc[refs].iloc[:,2:].div(t.loc[refs,j],axis=0)
    correction=z.median().where(z.count()>=10)
    r=t.loc[idx].iloc[2:]/correction
    if r.count()<10:
        return np.nan,r.count()
    return 1.-r.median()/base,r.count()

def run():
    x=data(1,ROOT)
    d=fits(x)
    save(d,ROOT/'fits.csv')
    save(x[x.star==0][['run','scan_id','mjd','y','w','phase']],ROOT/'target.csv')
    other=ROOT.parent/'floor'
    r=pd.read_csv(other/'calibration.csv')
    r=r[(r.pool=='all')&(r.part=='all')].set_index('early')
    b=pd.read_csv(other/'placebos.csv').set_index(['visit','star'])
    mag=pd.read_csv(other/'controls.csv').set_index('star').w1mpro
    t=d.pivot(index='star',columns='visit',values='mean')
    grains=pd.read_csv(ROOT.parent/'radiance/grains.csv')
    selective=grains[(grains.lambda0_um==2.)&(grains.beta==2.)].C1_mJy.item()
    slopes=np.array([selective,6.101243735184])/7.312493577266
    rows=[]
    tests=[]
    for j in (0,1):
        for width in (.05,.10,.20):
            refs=mag[(mag-7.98).abs()<=width+1.e-9].index.intersection(t.index)
            refs=refs[t.loc[refs,j].notna()&(t.loc[refs].iloc[:,2:].count(axis=1)>=10)]
            a1,n=loss(t,refs,0,j)
            f1=t.loc[0,j]
            f2=r.loc[j,'mean']
            w1=a1*f1
            w2=r.loc[j,'loss']
            forecasts=slopes*w2
            blanks=[]
            for idx in refs:
                if (j,idx) not in b.index:
                    continue
                v,k=loss(t,refs.drop(idx),idx,j)
                if not np.isfinite(v):
                    continue
                u=b.loc[(j,idx),'loss']
                blanks.append((v*f1,u*f2))
                rows.append(dict(star=idx,early=j,width=width,n=k,delta1=v*f1,delta2=u*f2))
            if len(blanks)<10 or not np.isfinite(w1):
                continue
            y,z=np.array(blanks).T
            # Add the measured W2 loss and the two alternative W1 predictions
            # to each reference pair. Classify by distance to the nearer slope.
            proposed=slopes[:,None]*(w2+z)
            planted=forecasts[:,None]+y
            selected=np.abs(planted-proposed[1])<np.abs(planted-proposed[0])
            recovery=np.mean(selected==np.array([[False],[True]]),axis=1)
            for i,model in enumerate(['grains','grey']):
                null=y-slopes[i]*z
                diff=w1-forecasts[i]
                tests.append(dict(early=j,width=width,stars=len(refs),visits=n,controls=len(y),model=model,
                         w1_loss=w1,w2_loss=w2,prediction=forecasts[i],residual=diff,
                         noise=1.4826*np.median(abs(null-np.median(null))),
                         as_far=(abs(null)>=abs(diff)).sum(),recover=recovery[i]))
    q=pd.DataFrame(tests)
    print(q.round(3).to_string(index=False),flush=True)
    save(pd.DataFrame(rows),ROOT/'placebos.csv')
    save(q,ROOT/'comparison.csv')

if __name__=='__main__': run()
