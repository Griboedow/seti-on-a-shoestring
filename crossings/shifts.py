"""Repeat selection with displaced windows. Use --opencl for FP64 acceleration with PyOpenCL 2026.1.5."""
from score import np,pd,ROOT,SCR,verify,load,compare,interp,offsets,displaced,DISC,GRID
import sys,time,json
from scipy.stats import rankdata

class OpenCL:
    def __init__(self):
        import pyopencl as cl
        dev=next(d for p in cl.get_platforms() for d in p.get_devices() if
                 d.type & cl.device_type.GPU and 'cl_khr_fp64' in d.extensions)
        self.cl=cl
        self.ctx=cl.Context([dev])
        self.queue=cl.CommandQueue(self.ctx)
        self.kernel=cl.Program(self.ctx,(ROOT/'correlation.cl').read_text()).build().correlate
        self.buffers=[cl.Buffer(self.ctx,cl.mem_flags.READ_WRITE,2*8*k) for k in (66,4095*66,4095)]

    def __call__(self,first,second):
        cl,q=self.cl,self.queue
        a,b,c=self.buffers
        size=second.shape[1]
        assert first.shape==(2,66) and second.shape==(2,size,66) and 0<size<=4095
        cl.enqueue_copy(q,a,np.ascontiguousarray(first,dtype='f8'))
        cl.enqueue_copy(q,b,np.ascontiguousarray(second,dtype='f8'))
        self.kernel(q,(128*size*2,),(128,),a,b,c,np.int32(size))
        out=np.empty((2,size),dtype='f8')
        cl.enqueue_copy(q,out,c)
        return out

def audit(device):
    rng=np.random.default_rng(411)
    for count in (1,137,4095):
        a,b=[rng.standard_normal(size=s)+30217. for s in ((2,66),(2,count,66))]
        a[:,5]=np.nan
        b[:,rng.random((count,66))<.08]=np.nan
        b[:,0]=a
        expect=compare(a,b)[1]
        got=device(a,b)
        np.testing.assert_allclose(got,expect,rtol=0,atol=1.e-8,equal_nan=True)
        print(count,'synthetic pairs per band, max discrepancy',np.nanmax(abs(expect-got)))

def collect(device):
    stars=pd.read_csv(ROOT/'targets.csv')
    verify(True)
    assert (ROOT/'tests.csv').is_file()
    output=np.full((2,len(stars),4095),np.nan)
    start=time.monotonic()
    checks=[]
    for i,r in enumerate(stars.itertuples()):
        a,b=[load(r,k,False) for k in '12']
        if a is None or b is None:continue
        shifts=offsets(r.tic,b)
        if not len(shifts):continue
        for j,g in enumerate((DISC,GRID)):
            first=interp(a,g)
            if np.isfinite(first[0]).sum()<58:continue
            if device:
                second=interp(b,g,shifts)
                got=device(first,second)
                pick=slice(None,None,127)
                want=compare(first,second[:,pick])[1]
                err=abs(got[:,pick]-want)
                checks.extend(err[np.isfinite(err)].tolist())
                np.testing.assert_allclose(got[:,pick],want,rtol=0,atol=1.e-8,equal_nan=True)
                output[j,i,:len(shifts)]=got.min(0)
            else:output[j,i,:len(shifts)]=displaced(a,b,shifts,g)
        if (i+1)%64==0:print(i+1,round(time.monotonic()-start,1),flush=True)
    np.save(SCR/'displaced.npy',output)
    check=dict(comparisons=len(checks),max_abs_error=max(checks,default=None))
    print(check)
    return stars.tic.to_numpy(),output,check

def summarize(tics,output,check):
    by_id=np.argsort(tics)
    a,b=output[:,by_id]
    # The shifted observation is part of its own null pool, so count it once.
    count=np.isfinite(b).sum(axis=1)
    rank=rankdata(-b,method='max',axis=1,nan_policy='omit')
    ok=(b>=.45)&(count[:,None]>=1025)&(12.*rank<=.05*count[:,None])
    chosen=np.argsort(-a,axis=0,kind='stable')[:12]
    nomin=np.take_along_axis(a,chosen,axis=0)
    test=np.take_along_axis(b,chosen,axis=0)
    accepted=(nomin>=.45)&np.take_along_axis(ok,chosen,axis=0)
    out=dict(trials=int(a.shape[1]),eligible_approaches=int(np.isfinite(a).sum()),
             eligible_departures=int(np.isfinite(b).sum()),
             median_eligible_approaches=float(np.median(np.isfinite(a).sum(0))),
             top12_over_threshold=int((nomin>=.45).sum()),
             over_both=int(((nomin>=.45)&(test>=.45)).sum()),
             trials_with_any=int(accepted.any(axis=0).sum()),passes=int(accepted.sum()),
             stars_passing=int(np.unique(tics[by_id][chosen[accepted]]).size),cpu_check=check)
    print(out)
    verify(True)
    (ROOT/'displaced.json').write_text(json.dumps(out,indent=2)+'\n',newline='\n')

if __name__=='__main__':
    device=OpenCL() if '--opencl' in sys.argv else None
    if device:audit(device)
    if '--test' not in sys.argv:summarize(*collect(device))
