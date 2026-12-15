"""Audit centering, masking, nearby bright pixels and the independent binary fit."""
from spectrum import *
from astropy.io import fits

def neighbor(r):
    root=ROOT.parent/'binary'/'scratch' if r.id==ID else SCR
    with fits.open(root/(r.key+'.fits')) as h:
        a=h['IMAGE'].data.astype(float)
        flags=h['FLAGS'].data.astype('i8')
        ok=np.isfinite(a)&((flags&~(1<<21))==0)
        y,x=np.indices(a.shape)
        d=np.hypot(x-r.x-r.dx,y-r.y-r.dy)
        sky=np.median(a[ok&(d>6)&(d<10)])
        core=np.sum((a-sky)[ok&(d<1.6)])
        outer=(a-sky)[ok&(d>2.4)&(d<5.)]
        if len(outer)<20 or core<=0:return np.nan
        return float(np.max(outer)/core)

def run():
    q=data()
    prev=pd.read_csv(ROOT.parent/'binary'/'fits.csv').set_index('key')
    v=q[q.accepted].copy()
    v['outer_peak']=[neighbor(r) for r in v.itertuples()]
    v['offset']=np.hypot(v.dx,v.dy)
    v['masked']=1.-v.n_good/v.n_total
    v['other_mJy']=v.key.map(prev[prev.accepted].star_mJy)
    v['relative']=v.flux/v.other_mJy-1.
    v[['id','det','release','key','outer_peak','offset','masked','other_mJy','relative']].to_csv(
        ROOT/'quality.csv',index=False,float_format='%.10g',lineterminator='\n')
    u=v.assign(group=np.where(v.id==ID,'binary','field'))
    print(u.groupby(['group','det','release']).agg(n=('wave','size'),center=('offset','median'),
          center_p95=('offset',lambda z:z.quantile(.95)),peak=('outer_peak','median'),
          mask=('masked','mean'),both=('relative','count'),offset=('relative','median'),
          abs95=('relative',lambda z:z.abs().quantile(.95))).round(5).to_string())
    agg=v.groupby(['id','det']).outer_peak.median().unstack()
    print('Largest field outer peaks',agg.drop(index=ID).max(axis=1).nlargest(4).round(4).to_dict())
    print('LHS 1817',agg.loc[ID].round(5).to_dict())
    drop=agg.index[(agg.max(axis=1)>.075)&(agg.index!=ID)]
    print('Excluded in crowding check',list(drop))
    out=[]
    s,_,_=summary(q[~q.id.isin(drop)])
    out.append(compare(s).assign(check='crowding'))
    alt=q.copy()
    alt['accepted']&=(alt.id!=ID)|alt.key.isin(prev[prev.accepted].index)
    alt.loc[alt.id==ID,'mJy']=alt.loc[alt.id==ID,'key'].map(prev.star_mJy)
    s,_,_=summary(alt)
    out.append(compare(s).assign(check='multi_source'))
    tab=pd.concat(out,ignore_index=True)
    tab.to_csv(ROOT/'quality_checks.csv',index=False,float_format='%.10g',lineterminator='\n')
    print(tab[['check','release','det','target','n_stars']].round(4).to_string(index=False))

if __name__=='__main__':run()
