"""Tabulate per-scan filter responses for a dense orbit search."""
from motions import *
from scipy.ndimage import map_coordinates
from scipy.signal import oaconvolve
from eight.stack import normalize,kernel,robust

DF=5.
DR=.10
X=np.arange(-24000,24001)*DF
TABLE=pd.read_csv(ROOT/"forecast.csv")
LIMITS=pd.read_csv(ROOT/"bounds.csv")
assert tuple(LIMITS.key)==KEYS
BASE=SCR/"surface"/sha(__file__)[:10]
BASE.mkdir(exist_ok=True,parents=True)

def read(r):
    with np.load(SCR/(r.key+".npz")) as f:
        y=f["power"]
        freq=f["frequency"]
    assert np.isfinite(y).all() and len(y)==r.nt
    d=(freq[-1]-freq[0])/(len(freq)-1)
    assert d>0 and abs(d+r.foff*1.e6)<.00001
    return y,freq[0],d

def prefilter(r):
    y,first,channel=read(r)
    return np.stack([normalize(v)[0] for v in y]),first,channel

def local_filter(z,width):
    h=kernel(width).astype("f4")
    return oaconvolve(z,h,mode="same")

def make_surface(i):
    row=TABLE.iloc[i]
    lim=LIMITS.iloc[i]
    assert row.key==lim.key
    z,first,channel=prefilter(row)
    rates=DR*np.arange(np.floor(lim.min_rate/DR)-1,np.ceil(lim.max_rate/DR)+2)
    result=np.zeros((len(rates),len(X)),dtype="f4")
    T=row.nt*row.tsamp
    ix=np.arange(z.shape[1])
    for j,y in enumerate(z):
        u=(j+.5)*row.tsamp-T*.5
        bend=lim.nominal_bend
        for k,r in enumerate(rates):
            off=r*u+bend*(2*u/T)**2
            width=abs(r+8*bend*u/T**2)*row.tsamp/channel
            smooth=local_filter(y,width)
            loc=(lim.midpoint_hz+off-first+X)/channel
            assert loc.min()>1000 and loc.max()<len(y)-1000
            result[k]+=np.interp(loc,ix,smooth).astype("f4")
    return result,rates[0]

def surface(i):
    path=BASE/(KEYS[i]+".npy")
    if not path.exists():
        a,r=make_surface(i)
        with path.with_suffix(".tmp").open("wb") as s:np.save(s,a)
        path.with_suffix(".txt").write_text(repr(float(r)))
        path.with_suffix(".tmp").replace(path)
        print(utc().isoformat(timespec="seconds"),"prepared",KEYS[i],a.shape,flush=True)
    return np.load(path,mmap_mode="r"),float(path.with_suffix(".txt").read_text())

def standard(arr):
    med=np.median(arr,axis=1)
    centered=arr-med[:,None]
    scale=1.4826*np.median(abs(centered),axis=1)
    assert np.all(scale>0) and np.isfinite(scale).all()
    return np.clip(centered/scale[:,None],-6.,6.)

def estimate(q,i,plane):
    # q holds three accurate frequency factors per scan per trial orbit.
    result,start=plane
    T=TABLE.nt.iat[i]*TABLE.tsamp.iat[i]
    mid=LIMITS.midpoint_hz.iat[i]
    coords=np.empty((2,len(q),len(GRID)),dtype="f8")
    coords[0]=(((q[:,2]-q[:,0])*CENTER/T-start)/DR)[:,None]
    coords[1]=(q[:,1,None]*GRID[None,:]-(mid+X[0]))/DF
    assert coords[0].min()>=0 and coords[0].max()<result.shape[0]-1
    assert coords[1].min()>=0 and coords[1].max()<result.shape[1]-1
    return standard(map_coordinates(result,coords,order=1,prefilter=False))

def times(r):
    return r.tstart+(np.arange(r.nt)[:,None]+np.array([0.,.5,1.])[None,:])*r.tsamp/86400

def direct(z,first,channel,ratios,grid=GRID):
    # Reference implementation for a few tracks, retaining curvature per integration.
    a=np.zeros((len(ratios),len(z),len(grid)),dtype="f4")
    ix=np.arange(z.shape[1])
    for k,path in enumerate(ratios):
        for j,u in enumerate(path):
            h=abs(u[2]-u[0])*CENTER/channel
            loc=(u[1]*grid-first)/channel
            assert loc.min()>500 and loc.max()<len(ix)-500
            a[k,j]=np.interp(loc,ix,local_filter(z[j],h))
    return a

def prepare(watch=False):
    for i,r in TABLE[TABLE.split=="fit"].iterrows():
        p=SCR/(r.key+".npz")
        while not p.exists():
            if not watch or utc()>=datetime(2026,12,16,0,10,tzinfo=timezone.utc):return
            time.sleep(40)
        surface(i)

if __name__=="__main__":prepare("--watch" in sys.argv)
