"""Two-band search for a periodic optical intensity spectrum on a moving planet."""
import sys,hashlib,json,argparse
from datetime import datetime,timezone
from spectrum import *
sys.path.insert(0,str(ROOT.parent/'doppler'))
import stack as st,refined as ref

PRED=ROOT/'predictions.csv'
LOCK=ROOT/'lock.json'
TEST=ROOT/'checked.csv'

def digest(f):
    return hashlib.sha256(f.read_bytes().replace(b'\r\n',b'\n')).hexdigest()

def fingerprints():
    paths=['protocol.md','spectrum.py','search.py','predictions.csv','../doppler/manifest.csv']
    paths+=['../doppler/'+k for k in ref.fingerprint()]
    return {f:digest(ROOT/f) for f in paths}

def tracks():
    for planet in pd.read_csv(ROOT.parent/'doppler'/'orbits.csv').itertuples():
        for model in ['circular']+ref.MODELS.get(planet.pl_name,[]):
            yield planet,model

def read_split(p,model,split):
    m,y=st.load(st.data_for(p,split))
    v,r,s=st.orbit(p,m) if model=='circular' else ref.orbit_model(p,m,model)
    return y,v,r,s,m.berv.to_numpy()

def spectra(y,r,s):
    z,g,cont=st.reduce_spectra(y)
    del cont
    arr=st.correlate(z,g,r,s)
    del z,g
    spec=np.empty((len(arr),2,HI-LO),dtype='c8')
    for i,flux in enumerate(arr):
        for b,x in enumerate(transforms(st.WAVE,flux)):spec[i,b]=x
    return spec

def score(z,k,phase):
    blue,red=project(z[:,k],phase)
    return dict(q=Q[k],ps=DELAY[k],spacing_GHz=M/Q[k],phi=phase,
                blue=blue,red=red,minimum=min(blue,red))

def aligned(spec,v,q,phase,scale):
    # The diagonal gives each night at its assigned velocity.
    pair=np.stack([shift(spec[:,b],v,q) for b in range(2)])
    return project(pair,phase)/scale[:,None,None]/np.sqrt(len(v))

def check(spec,v,berv,z,scale,k,phase,order):
    d=score(z,k,phase)
    m=d['minimum']
    rot=aligned(spec,v,Q[k],phase,scale[:,k])
    diag=rot.diagonal(axis1=1,axis2=2)
    np.testing.assert_allclose(diag.sum(axis=1),[d['blue'],d['red']],rtol=1.e-6,atol=1.e-6)
    d['both_positive_nights']=int((diag.min(axis=0)>0).sum())
    d['delay_rank']=int((project(z,phase).min(axis=0)>=m-1.e-9).sum())
    pdly=d['delay_rank']/len(Q)
    idx=np.arange(len(v))[None,:]
    count=0
    for j in range(0,len(order),1024):
        sel=order[j:j+1024]
        trial=np.minimum(*[a[idx,sel].sum(axis=1) for a in rot])
        count+=int((trial>=m-1.e-9).sum())
    pv=(count+1)/(len(order)+1)
    ctrl=[]
    for name,w in [('static',np.zeros_like(v)),('reverse',-v),('earth',berv)]:
        t=aligned(spec,w,Q[k],phase,scale[:,k])
        d[name]=t.diagonal(axis1=1,axis2=2).sum(axis=1).min()
        ctrl.append(d[name])
    adj=min(1.,48*max(pv,pdly))
    return dict(**d,p_delay=pdly,p_velocity=pv,adjusted_48=adj,
        beats_controls=m>max(ctrl),passed=adj<=.05 and m>max(0.,max(ctrl)))

def single(p,model,split,prior,j):
    y,v,r,s,berv=read_split(p,model,split)
    spec=spectra(y,r,s)
    del y
    z,scale=stacked(zip(spec,v))
    ident=dict(planet=p.pl_name,model=model,nights=len(v),v_span_kms=np.ptp(v),
        median_smear_kms=np.median(np.ptp(r,axis=1))*st.STEP)
    np.savez_compressed(SCR/f'{j:02d}_{split}.npz',z=z,scale=scale)
    if split=='early':
        sel,phase=peaks(z)
        return [dict(**ident,rank=i+1,**score(z,k,phase[k])) for i,k in enumerate(sel)]
    selected=prior[(prior.planet==p.pl_name)&(prior.model==model)].sort_values('rank')
    assert len(selected)==3
    rng=np.random.default_rng(591162+j)
    order=np.argsort(rng.random((19999,len(v))),axis=1)
    return [dict(**ident,rank=row.rank,**check(spec,v,berv,z,scale,int(row.q-Q[0]),row.phi,order))
            for row in selected.itertuples()]

def run(late):
    if late:
        assert json.loads(LOCK.read_text())==fingerprints()
        prior=pd.read_csv(PRED,float_precision='round_trip')
        assert len(prior)==48
    else:prior=None
    rows=[]
    split='late' if late else 'early'
    for j,(p,model) in enumerate(tracks()):
        rows+=single(p,model,split,prior,j)
        print(datetime.now(timezone.utc),split,j,p.pl_name,model,len(rows),flush=True)
        pd.DataFrame(rows).to_csv(SCR/f'{split}_partial.csv',index=False)
    assert len(rows)==48
    if late:
        pd.DataFrame(rows).to_csv(TEST,index=False)
    else:
        pd.DataFrame(rows).to_csv(PRED,index=False)
        LOCK.write_text(json.dumps(fingerprints(),indent=2)+'\n')

if __name__=='__main__':
    cli=argparse.ArgumentParser()
    cli.add_argument('--late',action='store_true')
    run(cli.parse_args().late)
