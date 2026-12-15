"""Inject a screen into one real giant at a time at fixed catalogue coverage."""
from validate import np,pd,ROOT,SCR,verify,save
from energy import curves,thermal,band,bounds,F0

def check_grid():
    # The independent temperatures need not coincide with any grid point.
    m=pd.read_csv(ROOT/'floors.csv')
    temp=np.random.default_rng(8554).uniform(150.,450.,3000)
    for stretch,q in m.groupby('stretch'):
        v=thermal(temp,stretch)*(5000./temp[:,None])**4
        low=q.set_index('channel').loc[['W3','W4','sum'],'floor_mjy'].to_numpy()
        assert (np.c_[v,v.sum(axis=1)]>=low).all()
    return m

def append_screen(d,loss,scale,limits):
    # The peers remain fixed. A single artificial screen changes none of them.
    mag=-2.5*np.log10(1.-loss)
    fks=F0[0]*10.**(-.4*d.Ksmag.to_numpy())
    extra=scale*loss
    flux_ks=(1.-loss)+extra[:,0]/fks
    kd=-2.5*np.log10(flux_ks)
    g=d[['g','g1','g2']].to_numpy()+mag
    k=d[['k','k1','k2']].to_numpy()+kd[:,None]
    grey=abs(g-k).max(axis=1)<=.12
    dim=np.minimum(g.min(axis=1),k.min(axis=1))
    first=grey&(dim>=d.step.to_numpy())
    _,req=bounds(d.assign(minimum=dim),limits)
    # A reported upper limit is a censored observation. Test zero added
    # baseline and assign the full upper limit as one noise scale.
    flux=[]
    good=[]
    for j in [3,4]:
        upper=d[f'q{j}'].eq('U').fillna(False).to_numpy(dtype=bool)
        raw=d[f'f{j}'].to_numpy()
        error=d[f'w{j}mpro_error'].to_numpy()
        rms=np.where(upper,raw,raw*error*.4*np.log(10.))
        val=np.where(upper,0.,raw*(1.-loss))+extra[:,j-2]
        rms=np.maximum(rms,.05*val)
        good.append((val>=5.*rms)&(val>=1.5*d[f'star_w{j}'].to_numpy()*flux_ks))
        flux.append(val+3.*rms)
    a,b=flux
    meets=(np.c_[a,b,a+b]>=req).all(axis=1)
    final=first&good[0]&good[1]&meets
    return first,final

def main():
    a=verify()
    curves()
    limits=check_grid()
    d=pd.read_csv(SCR/'joint.csv')
    assert d.source_id.equals(a.source_id)
    T=np.array([150.,250.,350.,450.])
    weights=(5000./T[:,None])**4*np.c_[band(T,0),thermal(T)]
    lum=(d.Radius.to_numpy()*d.pi.to_numpy())**2*(d.Teff.to_numpy()/5000.)**4
    rows=[]
    for title,v in zip(['150','250','350','450','150+450'],[*weights,(weights[0]+weights[-1])/2]):
        for loss in [0.,.05,.10,.20,.30,.50]:
            first,final=append_screen(d,loss,lum[:,None]*v,limits)
            assert not (final&~d.both.to_numpy()).any()
            if loss==0:np.testing.assert_array_equal(first,d.selected.to_numpy())
            rows.append(dict(K=title,intercepted=loss,stars=len(d),two_bands=int(d.both.sum()),
                       selected=first.sum(),selected_with_both=(first&d.both).sum(),recovered=final.sum(),
                       fraction=final.mean(),given_two_bands=final.sum()/d.both.sum()))
    save(pd.DataFrame(rows),'power.csv')
    print(pd.DataFrame(rows).pivot(index='intercepted',columns='K',values='recovered').to_string())
if __name__=='__main__':main()
