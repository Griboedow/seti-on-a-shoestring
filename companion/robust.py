"""Use a robust pixel loss and a separate median over individual frames."""
import numpy as np
import pandas as pd
from scipy.ndimage import map_coordinates
from spatial import ROOT,load,visits,equations,solve,qstar

def design(d,c):
    x=d['xx']-c[0]
    y=d['yy']-c[1]
    use=(np.hypot(x,y)<=5)&np.isfinite(d['img'])
    x=x[use]
    y=y[use]
    def kernel(dx,dy):
        return map_coordinates(d['clean'],[y+d['u'][1]-dy,x+d['u'][0]-dx],order=3)
    return (np.column_stack([kernel(0,0),kernel(*(d['l']-d['v']))])/d['noise'],
            np.column_stack([np.ones(len(x)),x,y]),d['img'][use]/d['noise'])

def irls(frames,dx,dy,limit=1.5,locked=None):
    samples=[design(d,d['v']+[dx,dy]) for d in frames]
    size=sum(len(a) for a,b,y in samples)
    x=np.zeros((size,2+3*len(frames)))
    i=0
    for j,(a,b,y) in enumerate(samples):
        x[i:i+len(y),:2]=a
        x[i:i+len(y),2+j*3:5+j*3]=b
        i+=len(y)
    y=np.concatenate([y for a,b,y in samples])
    if locked is not None:
        y=y-locked*x[:,0]
        x=x[:,1:]
    weight=np.ones(size)
    for _ in range(35):
        b=np.linalg.solve((x.T*weight)@x,(x.T*weight)@y)
        resid=x@b-y
        w=np.minimum(1,limit/np.maximum(np.abs(resid),1e-8))
        if np.max(np.abs(weight-w))<1e-5:
            break
        weight=w
    rho=np.where(np.abs(resid)<limit,resid**2,2*limit*np.abs(resid)-limit**2)
    return dict(star=b[0] if locked is None else locked,
                neighbor=b[1] if locked is None else b[0],loss=rho.sum())

def run():
    frames=[load(r,3) for r in visits().itertuples()]
    samples=[]
    for f in [frames,frames[:5],frames[5:],frames[::2],frames[1::2]]:
        for limit in [1.5,2.5,4.0]:
            r=irls(f,0,0,limit)
            held=irls(f,0,0,limit,locked=qstar)
            samples.append(dict(scans=' '.join(z['scan'] for z in f),limit=limit,
                                delta_mag=2.5*np.log10(r['star']/qstar),
                                loss_fixed=held['loss']-r['loss'],**r))
    summary=pd.DataFrame(samples)
    summary.to_csv(ROOT/'robust.csv',index=False,float_format='%.8g')
    print(summary.loc[summary.limit==1.5].round(5).to_string(index=False))
    grid=pd.read_csv(ROOT/'blank_sky.csv')
    frameset=[]
    for dx,dy in [(0,0)]+list(zip(grid.dx,grid.dy)):
        coeff=[solve(*equations(d,d['v']+[dx,dy]))['star'] for d in frames]
        r=irls(frames,dx,dy)
        baseline=qstar if (dx,dy)==(0,0) else 0
        frameset.append(dict(dx=dx,dy=dy,robust_excess=r['star']-baseline,
                             median_excess=np.median(coeff)-baseline,
                             extreme_frame=max(coeff),min_frame=min(coeff)))
    values=pd.DataFrame(frameset)
    values.to_csv(ROOT/'sky_stress.csv',index=False,float_format='%.8g')
    for k in ['robust_excess','median_excess']:
        null=values[k].to_numpy()[1:]
        target=values[k].iloc[0]
        print(k,'target',target,'sky mean/std',np.mean(null),np.std(null),
              'N as bright',(null>=target).sum(),'highest',null.max())

if __name__=='__main__':
    run()
