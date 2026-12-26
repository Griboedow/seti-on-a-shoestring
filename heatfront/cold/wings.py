"""Look for a 2 arcsec thin spherical shell beneath the variable point source."""
import numpy as np
import pandas as pd
from scipy.special import roots_legendre

from forecast import requirement,LOS
from geometry import Map


def beam_shell(m,e,n,res=1):
    mu,w = roots_legendre(12*res)
    theta = np.arange(32*res)*2*np.pi/(32*res)
    radius = 2*np.sqrt(1-((mu+1)/2)**2)
    dx = (radius[:,None]*np.sin(theta)).ravel()
    dy = (radius[:,None]*np.cos(theta)).ravel()
    flux = np.repeat(w/2/len(theta),len(theta))
    return m.beam(e[:,None]-dx,n[:,None]-dy)@flux


def design(m,x,y):
    width = int(np.ceil(8/m.scale))
    j,i = np.mgrid[-width:width+1,-width:width+1].reshape(2,-1)
    col,row = i+round(x),j+round(y)
    e,n = m.pix @ [col-x,row-y]
    use = np.hypot(e,n) <= 8
    e,n,col,row = [q[use] for q in (e,n,col,row)]
    point = m.beam(e,n)
    # Position derivatives of an elliptical Gaussian span e*B and n*B.
    matrix = np.column_stack((np.ones(len(e)),e,n,point,e*point,n*point,beam_shell(m,e,n)))
    weight = np.linalg.pinv(matrix)[-1]
    assert np.max(abs(weight@matrix - [0,0,0,0,0,0,1])) < 1e-10
    return e,n,col,row,weight


def extract(name,peak,refs):
    m = Map(name)
    e,n,col,row,weight = design(m,m.x,m.y)
    step = np.linalg.solve(m.pix,np.diag([18,18]))
    assert np.allclose(step,np.rint(step),atol=1e-8)
    grid = np.mgrid[-15:16,-15:16].reshape(2,-1)
    r = np.linalg.norm(grid,axis=0)
    dx,dy = np.rint(step@grid[:,(r>=2)&(r<=15)]).astype(int)
    image = lambda x,y: np.asarray(m.image[y,x],float)*1000/m.bias
    center = image(col,row) @ weight
    blanks = image(col[None,:]+dx[:,None],row[None,:]+dy[:,None]) @ weight
    # Re-sample with finer quadrature when injecting.
    recovery = beam_shell(m,e,n,2) @ weight
    assert abs(recovery-1)<1e-7
    leakage=[]
    for offset in (0.,.5):
        for size in (.9,1.,1.1):
            for theta in np.arange(72)*np.pi/36:
                templ = m.beam((e-offset*np.sin(theta))/size,(n-offset*np.cos(theta))/size)
                leakage.append(peak*(templ@weight))
    ref_slope=[]
    for ref in refs.itertuples():
        x,y = m.wcs.world_to_pixel_values(ref.ra,ref.dec)
        _,_,a,b,w = design(m,float(x),float(y))
        ref_slope.append(image(a,b) @ w/getattr(ref,name))
    return dict(signal=center,blank=blanks,recovery=recovery,
                lo=min(leakage),hi=max(leakage),ref=np.array(ref_slope))


def summarize(names,data,label,sparse):
    mean = lambda key: np.mean([data[name][key] for name in names],axis=0)
    blank = mean("blank")
    blank = blank[np.isfinite(blank)]
    med = np.median(blank)
    residual = blank-med
    noise = 1.4826*np.median(abs(residual))
    signal = mean("signal")-med
    result=dict(name=label,mJy=signal,noise=noise,z=signal/noise,blanks=len(blank),median=med,
                off_high=np.sum(residual>=4*noise),off_low=np.sum(residual<=-4*noise),
                leakage_low=mean("lo"),leakage_high=mean("hi"),upper=signal+4*noise-mean("lo"),
                ref_min=np.min(mean("ref")),ref_median=np.median(mean("ref")),ref_max=np.max(mean("ref")))
    for flux,key in [(1.,"full"),(.75,"attenuated"),(sparse,"sparse")]:
        result[key]=np.sum(residual+flux*mean("recovery")>=4*noise)
    return result


def run():
    peaks = pd.read_csv("../radio/peaks.csv")
    refs = pd.read_csv("../radio/field.csv")
    data = {r.map:extract(r.map,r.peak,refs) for r in peaks.itertuples()}
    # A 2 arcsec projected radius at 16.28 pc is 32.56 au.
    from astropy.constants import sigma_sb,au
    t = (2.7255**4+LOS/(16*np.pi*sigma_sb.value*(32.56*au.value)**2))**.25
    sparse = 1.e-4*LOS/requirement(1.,16.28,t,3.)["W"]
    result = [summarize([k],data,k,sparse) for k in data]
    for combo,tag in [(("ql2","ql3","ql4"),"QL"),(("se2","se3","ql4"),"SE")]:
        result.append(summarize(combo,data,tag,sparse))
    out = pd.DataFrame(result)
    print("T and sparse mJy",t,sparse)
    print(out.to_string(index=False))
    out.to_csv("wings.csv",index=False,float_format="%.8g")


if __name__=="__main__":
    run()
