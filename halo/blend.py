"""Stress test the inference when just one star varies in a blended image."""
from simulate import make
from train import *
from scipy.ndimage import map_coordinates
import requests,hashlib

URL='https://archive.stsci.edu/missions/kepler/fpc/prf/kplr13.2_2011265_prf.fits'
# Published Gaia offsets (Rappaport et al. Table 3) with the orientation of the stamp.
DX,DY=-2.48/3.97,2.18/3.97
FB=1/(1+10**(.4*(12.684-9.562)))

def detector():
    p=SCR/'prf.fits'
    if not p.exists():
        r=requests.get(URL,timeout=60)
        r.raise_for_status()
        p.write_bytes(r.content)
    (ROOT/'prf.sha256').write_text(hashlib.sha256(p.read_bytes()).hexdigest()+'  '+URL.split('/')[-1]+'\n')
    with fits.open(p) as f:
        # Interpolate within the triangle defined by the centre and two low-row corners.
        sel=[1,4,5]
        A=np.array([[f[k].header['CRVAL1P'],f[k].header['CRVAL2P'],1] for k in sel])
        weights=np.linalg.solve(A.T,[550,231,1])
        print('PRF weights',weights,'companion light fraction proxy',FB)
        patterns={str(k):f[k].data.astype(float) for k in sel}
        patterns['linear']=sum(w*patterns[str(k)] for w,k in zip(weights,sel))
    with fits.open(paths['target']) as f:
        available=(f[2].data&1)>0
    return patterns,available

def image(profile,x,y,available):
    yc,xc=np.mgrid[:12,:12].astype(float)
    # The PRF is oversampled by 50. Fit both coordinate zero points on the stamp.
    im=map_coordinates(profile,[(yc[None,:,:]-y[:,None,None])*50+274.5,
                                (xc[None,:,:]-x[:,None,None])*50+274.5],order=1,mode='constant',cval=0.)
    im=np.maximum(im,0)*available[None,:,:]
    return im/im.sum(axis=(1,2))[:,None,None]

def posfit(profile,available,P,f=FB):
    sel=np.arange(12)!=7
    z=P[:,:,sel]
    # The summed bleed column can be used to locate the binary in this diagnostic.
    # No individual pixel value in the saturated trail is fitted.
    def flatten(S):
        return np.column_stack((S[:,:,sel].reshape(len(S),-1),S[:,:,7].sum(axis=1)))
    data=flatten(P)
    def predict(x,y):
        return flatten((1-f)*image(profile,x,y,available)+f*image(profile,x+DX,y+DY,available))
    x=np.full(len(P),7.04)
    y=np.full(len(P),6.02)
    for it in range(7):
        a=predict(x,y)
        d=np.stack([(predict(x+.001,y)-a)*1000,(predict(x,y+.001)-a)*1000],axis=1)
        w=1/(.002+np.maximum(data,0))
        M=(d*w[:,None,:])@d.transpose(0,2,1)
        rhs=(d@(w*(data-a))[:,:,None])
        v=np.linalg.solve(M,rhs)[:,:,0]
        x+=np.clip(v[:,0],-.15,.15)
        y+=np.clip(v[:,1],-.15,.15)
    return x,y,np.abs(predict(x,y)-data).sum(axis=1)

def run():
    model,t,h,good,X,T,W,Z,idx=make()
    P=W[good]
    p0=T[good]
    U=model.flux(P)
    with fits.open(paths['target']) as f:
        full=np.nan_to_num(f[1].data['FLUX'][good].astype(float))/p0[:,None,None]
    patterns,available=detector()
    com=dict(np.load(SCR/'common.npz'))
    use=np.searchsorted(idx,com['idx'])
    assert np.array_equal(idx[use],com['idx'])
    Q=com['Q']
    a=h[idx][use]
    g=a-Q@(Q.T@a)
    den=g@(a*p0[use]/model.center)
    out=[]
    for name,profile in patterns.items():
        x,y,err=posfit(profile,available,full)
        print(name,'A xy and profile L1',np.median(x),np.median(y),np.median(err))
        # A+B comes directly from the measured stamp. Estimate just B from the PRF.
        # A then receives the remaining light. This keeps the observed baseline fixed.
        for dx,dy in [(0,0),(-.15,0),(.15,0),(0,-.15),(0,.15)]:
            B=image(profile,x+DX+dx,y+DY+dy,available)[:,:,np.arange(12)!=7]
            for f in ([.035,FB,.08] if dx==dy==0 else [FB]):
                A=(P/p0[:,None,None]-f*B)/(1-f)
                for key,pattern in [('A',A),('B',B)]:
                    missing=pattern*p0[:,None,None]*h[idx,None,None]
                    recovered=U-model.flux(P-missing)
                    gain=g@recovered[use]/den
                    out.append(dict(prf=name,component=key,dx=dx,dy=dy,light_B=f,
                        x_median=np.median(x),y_median=np.median(y),abs_misfit=np.median(err),
                        negative_mass=np.median(-np.minimum(0,pattern).sum(axis=(1,2))),response=gain))
    df=pd.DataFrame(out)
    print(df.query('dx==0 and dy==0').pivot(index=['prf','light_B'],columns='component',values='response').round(3))
    print(df.groupby('component').response.agg(['min','median','max']))
    df.to_csv(ROOT/'blend.csv',index=False,float_format='%.10g')

if __name__ == '__main__':
    run()
