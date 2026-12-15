"""Predict thermal floors using only light through Ks and seismic data."""
from archive import np,pd,ROOT,SCR,sys,json,time,hashlib
from energy import curves,reference,multipliers,bounds
from scipy.spatial import cKDTree

LOCK=['protocol.md','archive.py','energy.py','screen.py','inputs.csv','floors.csv',
      'selection.csv','predictions.csv','../radiance/sources.py','../radiance/inputs.csv']
def fingerprint():
    return {f:hashlib.sha256((ROOT/f).read_bytes().replace(b'\r\n',b'\n')).hexdigest() for f in LOCK}

def save(d,k):
    d.to_csv(ROOT/k,index=False,float_format='%.11g')

def radii(d,pipelines):
    T=np.sqrt(d.Teff/5777.)
    rs=pd.DataFrame({p:T*(d['Nmax-'+p]/3090.)*(135.1/d['DNu-'+p])**2 for p in pipelines})
    return rs.median(axis=1).where(rs.count(axis=1)>=2)

def select():
    x=pd.read_csv(SCR/'observations.csv')
    x['pi']=x.parallax-x.tentative_parallax_bias
    x['r1']=radii(x,['COR','GAU','A2Z','CAN'])
    x['r2']=radii(x,['ELS','SYD','DIA'])
    ok=(x.CatTab=='Gold')&x.EvolSt.isin(['RGB','RC'])
    print('Gold RGB or RC',ok.sum())
    ok&=x.Teff.between(3800,5500)&(x.e_Teff<=150)&x.feh.between(-1.5,.6)&(x.Numax>=10)
    ok&=x.Radius.between(3,30)&(x.e_Radius/x.Radius<=.06)&(x.e_Ksmag<=.05)&(x.Ksmag>=7)
    ok&=x.r1.between(2,40)&x.r2.between(2,40)&x.bp_rp.between(.75,2.4)
    print('Stellar and Ks cuts',ok.sum())
    ok&=(x.ruwe<1.3)&(x.pi/x.parallax_error>=30)&(x.ipd_frac_multi_peak<=1)
    ok&=(x.phot_bp_mean_flux_over_error>100)&(x.phot_rp_mean_flux_over_error>100)
    print('Astrometry and colour cuts',ok.sum())
    return x[ok].sort_values('KIC').reset_index(drop=True)

def regress(y,x):
    # All rows are unique. Exclude the current star even for equal distances.
    tree=cKDTree(x)
    _,near=tree.query(x,97)
    output=[]
    reg=np.diag([0.,.05,.05,.05,.05])
    for i,nn in enumerate(near):
        peers=nn[nn!=i][:96]
        assert len(peers)==96
        a=np.column_stack([np.ones(96),x[peers]-x[i]])
        v=y[peers]
        wt=np.ones(96)
        for _ in range(4):
            t=a.T*wt
            beta=np.linalg.solve(t@a+reg,t@v)
            residual=v-a@beta
            offset=np.median(residual,axis=0)
            s=np.maximum(.03,1.4826*np.median(abs(residual-offset),axis=0))
            wt=1./np.maximum(1.,np.max(abs((residual-offset)/s),axis=1)/2.)**2
        output.append(np.r_[y[i]-beta[0]-offset,s.max()])
    return np.asarray(output)

def features(q):
    d=q.copy()
    # G, Ks at the apparent angular size of one solar radius at 10 pc.
    v=d[['phot_g_mean_mag','Ksmag']].to_numpy()
    r=d[['Radius','r1','r2']].to_numpy()
    ang=5.*np.log10(r*d.pi.to_numpy()[:,None]/100.)
    y=(v[:,None,:]+ang[:,:,None]).reshape(-1,6)
    x=np.c_[d.Teff/100.,d.feh/.2,d.bp_rp/.12,np.log(d.Numax)/.25]
    res=regress(y,x)
    d[['g','k','g1','k1','g2','k2']]=res[:,:6]
    # One common scale across all reductions. Include the formal error floor.
    formal=np.hypot(d.e_Ksmag,5./np.log(10)*np.hypot(d.e_Radius/d.Radius,d.parallax_error/d.pi))
    d['scatter']=np.maximum(formal,res[:,-1])
    d['grey']=np.abs(res[:,:6:2]-res[:,1:6:2]).max(axis=1)<=.12
    d['minimum']=res[:,:6].min(axis=1)
    d['bright']=-res[:,:6].max(axis=1)
    d['step']=np.maximum(.20,2.5*d.scatter)
    d['selected']=d.grey&(d.minimum>=d.step)
    d['opposite']=d.grey&(d.bright>=d.step)
    return d

def run():
    x=select()
    curves()
    d=pd.concat([features(q) for _,q in x.groupby('EvolSt')]).sort_values('KIC')
    print(d.groupby('EvolSt').agg(count=('KIC','size'),grey=('grey','sum'),dim=('selected','sum'),
                                  bright=('opposite','sum'),scatter=('scatter','median')).to_string())
    m=multipliers()
    save(m,'floors.csv')
    cols='KIC source_id dr3_source_id EvolSt k g k1 g1 k2 g2 grey scatter minimum bright step selected opposite'.split()
    save(d[cols],'selection.csv')
    d['fraction'],limits=bounds(d,m)
    d[['min_w3','min_w4','min_sum']]=limits
    d[['star_w3','star_w4']]=reference(d.Teff,d.Ksmag)
    d.to_csv(SCR/'screen.csv',index=False)
    cols='KIC source_id dr3_source_id EvolSt Teff Numax Radius r1 r2 pi Ksmag minimum scatter fraction min_w3 min_w4 min_sum star_w3 star_w4'.split()
    claims=d[d.selected][cols].sort_values('min_sum',ascending=False)
    save(claims,'predictions.csv')
    print(claims[['KIC','fraction','min_w3','min_w4','min_sum']].head().round(4).to_string(index=False))
    (ROOT/'lock.json').write_text(json.dumps(fingerprint(),indent=2)+'\n')

if __name__=='__main__':
    if '--watch' in sys.argv:
        while not (ROOT/'inputs.csv').exists():time.sleep(30)
    run()
