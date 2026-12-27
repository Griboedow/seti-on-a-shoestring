"""Absolute wing light curves learned without seeing flux from the omitted column."""
from pathlib import Path
import sys
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'host'))
from shape import (np,pd,fits,study,inputs,CACHE,fetch,verify,PROJECT,FB,maximum_filter1d,
                   residual,transform,D,map_coordinates)


def save(frame,key):
    frame.to_csv(HERE/(key+'.csv'),index=False,float_format='%.13g')


def fit(wing,X,coords,quiet,fold,ix,ridge):
    total=wing.sum(axis=1)
    shape=wing/total[:,None]
    profile=np.log(total)
    w=np.zeros_like(shape)
    value=np.empty(len(ix))
    for k in np.unique(fold):
        test=fold==k
        train=quiet & ((ix<ix[test].min()-49)|(ix>ix[test].max()+49))
        mu=shape[train].mean(axis=0)
        z=(coords-coords[train].mean(axis=0))/coords[train].std(axis=0)
        aug=np.column_stack([np.ones(len(z)),z])
        terms=((shape[train]-mu)[:,None,:]*aug[train,:,None]).reshape(train.sum(),-1)
        res=residual(X[train],np.column_stack([terms,profile[train]]))
        S=res.T@res/train.sum()
        v=np.diag(S)[:-1]
        weight=np.linalg.solve(S[:-1,:-1]+np.diag(ridge*np.maximum(v,.01*np.median(v))),S[:-1,-1])
        w[test]=aug[test]@weight.reshape(4,-1)
        value[test]=((shape[test]-mu)*w[test]).sum(axis=1)-profile[test]
    return value,w


def design(h,ix,X,quiet,fold):
    steps=np.r_[0,np.linspace(1,len(h)-1,512).round().astype(int)]
    H=h[(ix[:,None]-steps)%len(h)]
    H[~quiet,1:]=0
    G=np.zeros_like(H)
    for k in np.unique(fold):
        m=fold==k
        G[m,0]=residual(X[m],H[m,0])
        m=m&quiet
        G[m,1:]=residual(X[m],H[m,1:])
    E=(G*H).sum(axis=0)
    keep=E>=.60*E[0]
    return H[:,keep],G[:,keep],E[keep],steps[keep]


def calibrated_b(ix,x,y,xx,yy):
    star=pd.read_csv(HERE.parent/'position/comparison.csv',dtype={'site':str})
    center=star[(star.site=='median')&(star.prf=='linear')].iloc[0]
    with fits.open(fetch()[1]) as hd:
        nodes=[1,4,5]
        mat=np.array([[hd[k].header['CRVAL1P'],hd[k].header['CRVAL2P'],1] for k in nodes])
        coeff=np.linalg.solve(mat.T,[550,231,1])
        profile=sum(w*hd[k].data.astype(float) for w,k in zip(coeff,nodes))
    cx=center.bx+x[ix]-np.median(x[ix])
    cy=center.by+y[ix]-np.median(y[ix])
    a=map_coordinates(profile,[(yy-cy[:,None])*50+274.5,(xx-cx[:,None])*50+274.5],order=1)
    a=np.maximum(a,0)
    return a/a.sum(axis=1,keepdims=True)


def fit_data(record,checksums):
    name,run,file,entry,other=record
    target=entry is None
    path=CACHE/file
    if not path.exists():
        print('Missing',name,run)
        return []
    verify(path,checksums[file])
    with fits.open(path) as hd:
        hdr=hd[1].header
        data=hd[1].data
        dt=hdr['TIMEDEL']
        t,x,y=[data[k].astype(float) for k in ['TIME','POS_CORR1','POS_CORR2']]
        ids=np.arange(len(t))
        valid=(data['QUALITY']==0)&np.isfinite(t+x+y)
        ok=np.isfinite(t)
        t=np.interp(ids,ids[ok],t[ok]-dt*ids[ok])+dt*ids
        h=study.template(t,dt,entry)
        if other is not None:
            valid &= study.template(t,dt,other)==0
        clean=maximum_filter1d(h,5,mode='constant')==0
        yy,xx=np.nonzero((hd[2].data&1)>0)
        col=xx+hdr['1CRV5P']
        if target:
            core=550
        else:
            c=np.nan_to_num(data['FLUX'][clean&valid].astype(float)).sum(axis=1)
            core=np.argmax(np.median(c,axis=0))+hdr['1CRV5P']
        tile=col!=core
        wing=data['FLUX'][:,yy[tile],xx[tile]].astype(float)
        valid &= np.isfinite(wing).all(axis=1)&(wing.sum(1)>0)
        ix=ids[valid]
        X=study.nuisance(t[ix],x[ix]/.1,y[ix]/.1)
        coord=np.column_stack([x[ix],y[ix],ix])
        fold=ix*8//len(t)
        quiet=clean[ix]
        grid=design(h,ix,X,quiet,fold)
        H,G,E,steps=grid
        early=fold<4
        ntrans=np.cumsum((h>0)&np.r_[True,h[:-1]==0])
        count=len(np.unique(ntrans[ix][h[ix]>0]))
        if target:
            # Consecutive samples of 26 and 27 have no intervening zero.
            boxes=[]
            for e in pd.read_csv(PROJECT/'smear/events.csv').itertuples():
                u=t[ix]-e.bkjd
                hi=e.duration_hours/48
                overlap=np.maximum(0,np.minimum(u+dt/2,hi)-np.maximum(u-dt/2,-hi))
                boxes.append(e.depth_ppm*1.e-6*overlap/dt)
            np.testing.assert_allclose(np.sum(boxes,axis=0),H[:,0],atol=1.e-14)
            count=sum(np.any(q>0) for q in boxes)
        energy=np.sum(h[ix]**2)/np.sum(h**2)
        modes=[('sum551',.01)]
        if target:
            modes.extend([('pixels',.01),('sum_both',.01),('sum551',.001),('sum551',.1)])
        result=[]
        for mode,ridge in modes:
            M=transform(col[tile]-core+550,mode)
            a=wing[ix]@M
            value,w=fit(a,X,coord,quiet,fold,ix,ridge)
            scores=(value@G)/E
            side=[(value[m]@G[m,0])/(H[m,0]@G[m,0]) for m in [early,~early]]
            centered=scores[1:]
            q=np.quantile(centered,.99) if len(centered) else np.nan
            amount=D if target else 1.
            gain=((-np.log1p(-amount*H))*G).sum(axis=0)/E
            losses=centered+gain[1:]
            ranks=(1+sum(centered>=scores[0]))/len(steps)
            power=np.mean(losses>q) if len(centered) else 0
            stats=dict(star=name,campaign=run,mode=mode,ridge=ridge,n=len(ix),events=count,
                       retained=energy,trials=len(centered),scale=scores[0],early=side[0],late=side[1],
                       q99=q,rank=ranks,power=power,zero=np.mean(centered>q) if len(centered) else 0,
                       eligible=count>=3 and energy>=.5 and power>=.8 and len(centered)>=100)
            if not target:
                result.append(stats)
                continue
            # The fitted statistic is now frozen. Only the artificial losses
            # need the total count and the absolute predicted B position.
            total=data['FLUX'][ix][:,yy,xx].astype(float).sum(axis=1)
            b=calibrated_b(ix,x,y,xx,yy)[:,tile]@M
            f=a/total[:,None]
            profiles={'A':(f-FB*b)/(1-FB),'B':b}
            rows=pd.DataFrame(dict(shift=steps,energy=E,observed=scores,uniform=gain))
            phot=dict(index=ix,fold=fold,quiet=quiet,template=h[ix],loss=value,
                      projected=G[:,0],wing_fraction=f.sum(axis=1),wing_dot=(w*f).sum(axis=1))
            i,j=np.nonzero(H)
            depth=D*H[i,j]
            for label,p in profiles.items():
                # Change in (predicted log wing - measured log wing).
                s=f.sum(axis=1)
                u=(w*f).sum(axis=1)
                v=p.sum(axis=1)
                z=(w*p).sum(axis=1)
                delta=(u[i]-depth*z[i])/(s[i]-depth*v[i])-u[i]/s[i]-np.log1p(-depth*v[i]/s[i])
                contributions=delta*G[i,j]
                addition=np.bincount(j,weights=contributions,minlength=len(E))/E
                expect=[contributions[(j==0)&m[i]].sum()/(H[m,0]@G[m,0]) for m in [early,~early]]
                sims=addition[1:]+centered
                lo,hi=np.quantile(sims,[.01,.99])
                recovered=np.mean(sims>q)
                stats.update({label+'_power':recovered,label+'_low':lo,label+'_high':hi,
                              label+'_expected':addition[0],label+'_early':expect[0],label+'_late':expect[1]})
                rows[label]=addition
                phot[label+'_fraction']=v
                phot[label+'_dot']=z
            if mode=='sum551' and ridge==.01:
                save(rows,'shifts')
                save(pd.DataFrame(phot),'cadences')
                drops=[]
                for event,local in enumerate(boxes,1):
                    r=np.zeros(len(ix))
                    for k in np.unique(fold):
                        m=fold==k
                        r[m]=residual(X[m],local[m])
                    mask=G[:,0]-r
                    mask-=r*(r@mask)/(r@r)
                    drops.append(dict(event=event,n=sum(local>0),scale=(value@mask)/(mask@mask)))
                save(pd.DataFrame(drops),'omissions')
                raw=data['RAW_CNTS'][ix][:,yy[tile],xx[tile]].astype(float)
                assert np.all(raw>0)
                raw*=hdr['GAIN']/(hdr['NUM_FRM']*hdr['INT_TIME'])
                raw-=np.median((raw-wing[ix])[quiet],axis=0)
                floor=np.median(wing[ix][quiet],axis=0)
                far=floor<np.percentile(floor,25)
                raw-=np.median((raw-wing[ix])[:,far],axis=1)[:,None]
                check,_=fit(raw@M,X,coord,quiet,fold,ix,ridge)
                raw_score=(check@G)/E
                raw_side=[(check[m]@G[m,0])/(H[m,0]@G[m,0]) for m in [early,~early]]
                save(pd.DataFrame([dict(scale=raw_score[0],early=raw_side[0],late=raw_side[1],
                        q99=np.quantile(raw_score[1:],.99),
                        rank=np.mean(raw_score>=raw_score[0]))]),'raw')
            result.append(stats)
    return result


def main():
    checksums={name:sha for name,sha,url in inputs()}
    controls=[]
    for record in study.campaigns():
        result=fit_data(record,checksums)
        if record[3] is None:
            out=pd.DataFrame(result)
            save(out,'scores')
            print(out.round(4).to_string(index=False),flush=True)
        else:
            controls.extend(result)
    df=pd.DataFrame(controls)
    print(df.round(3).to_string(index=False))
    save(df,'controls')

if __name__=='__main__':
    main()
