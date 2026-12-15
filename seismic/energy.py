"""Band-integrated lower limits on the apparent flux from reradiated power."""
from archive import np,pd,ROOT,sys,hashlib,SESSION
sys.path.insert(0,str(ROOT.parent/'radiance'))
from sources import RS,PC,F0,response,SCR
from astropy.constants import c,h,k_B

def curves():
    # Reuse the laboratory and Vega inputs only.
    tab=pd.read_csv(ROOT.parent/'radiance/inputs.csv')
    for s in tab.itertuples():
        if s.name not in ['Ks.xml','sec6_4a.tbl3.html','RSR-W3.txt','RSR-W4.txt','vega.fits']:continue
        p=SCR/s.name
        if not p.exists():
            r=SESSION.get(s.url,timeout=90)
            r.raise_for_status()
            p.write_bytes(r.content)
        content=p.read_bytes()
        if s.name=='sec6_4a.tbl3.html':
            content=b' '.join(content.split(b'<pre>')[1].split(b'</pre>')[0].split())
        assert hashlib.sha256(content).hexdigest()==s.sha256,s.name

def band(t,j,stretch=1.):
    # Flux in catalogue mJy for a blackbody of one solar radius at 1 kpc.
    w,q=response(j,stretch)
    t=np.asarray(t,float).reshape(-1)
    dw=np.r_[np.diff(w)[0],w[2:]-w[:-2],np.diff(w)[-1]]*.5
    scale=np.pi*(RS/(1000*PC))**2
    weight=scale*dw*q*(2*h.value*c.value**2/w**5)
    x=h.value*c.value/(w*k_B.value)
    keep=weight>0
    return np.concatenate([1./np.expm1(x[keep]/s[:,None])@weight[keep]
                      for s in np.array_split(t,max(1,int(np.ceil(len(t)/200))))])

def thermal(t,stretch=1.):
    return np.column_stack([band(t,3),band(t,4,stretch)])

def reference(t,ks,stretch=1.):
    return thermal(t,stretch)*(F0[0]*10.**(-.4*np.asarray(ks))/band(t,0))[:,None]

def multipliers():
    # At every wavelength B(T) is increasing. Over [a,b] the lower bound
    # B(a)/b^4 covers the full interval and survives convex combinations.
    T=np.linspace(150.,450.,3001)
    summary=[]
    for stretch in [1.,1.033]:
        q=thermal(T[:-1],stretch)*(5000./T[1:,None])**4
        for kind,b in zip(['W3','W4','sum'],[q[:,0],q[:,1],q.sum(axis=1)]):
            i=b.argmin()
            summary.append(dict(stretch=stretch,channel=kind,lo=T[i],hi=T[i+1],floor_mjy=b[i]))
    return pd.DataFrame(summary)

def bounds(d,m):
    r=d[['Radius','r1','r2']].min(axis=1).to_numpy()
    f=1-10**(-.4*np.maximum(0,d.minimum.to_numpy()-2*d.scatter.to_numpy()))
    luminosity=(r*d.pi.to_numpy())**2*(d.Teff.to_numpy()/5000.)**4
    lim=m.groupby('channel').floor_mjy.min().loc[['W3','W4','sum']].to_numpy()
    return f,.7*(f*luminosity)[:,None]*lim
