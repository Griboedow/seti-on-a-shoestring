"""Recheck the one closer neighbour with neither star setting the frame zero point."""
from quiet import setup,ROOT,records,measure,trials,ground,Time,SkyCoord,save,np,pd
from scipy.stats import spearmanr

def run():
    p=setup()
    d=pd.read_csv(ROOT/'dr24.csv',dtype={'oid':'Int64'}).set_index('node')
    c=pd.read_csv(ROOT/'dr24_controls.csv')
    x=pd.read_csv(ROOT/'pixels.csv')
    i=x[x.closer].node.item()
    assert i==180
    q=c[c.node==i].sort_values('separation')
    b=q.iloc[0]
    assert int(b.oid)==827101100009396
    other=q.iloc[1:].to_dict('records')
    u,v=[ground.combine({key:r[key] for key in ['excess','err','ref_mag']},other)[0] for r in [d.loc[i],b]]
    assert min(u['nc'],v['nc'])>=3
    ratio=10**(-.4*(v['ref_mag']-u['ref_mag']))*v['corrected']/u['corrected']
    ctrl=[int(r['oid']) for r in other]
    ids=[int(d.loc[i,'oid']),int(b.oid),*ctrl]
    curves=records(set(ids))
    r=p.loc[i]
    t=Time(ground.mjd(r),format='mjd',scale='utc',location=ground.PALOMAR)
    coord=SkyCoord(r.RA,r.Dec,unit='deg')
    center=t.mjd+t.light_travel_time(coord,kind='heliocentric').to_value('day')
    a,b,*pool=[measure(curves[k],center) for k in ids]
    both=list(trials([a,*pool]))
    pairs=pd.merge_asof(pd.DataFrame(both).sort_values('hmjd'),
           pd.DataFrame(trials([b,*pool])).sort_values('hmjd'),on='hmjd',direction='nearest',
           tolerance=1/86400.,suffixes=('_a','_b')).dropna()
    save(pairs,'resolved_nights.csv')
    result=dict(node=i,primary=ids[0],secondary=ids[1],primary_excess=u['corrected'],secondary_excess=v['corrected'],
          primary_z=u['z'],secondary_z=v['z'],added_ratio=ratio,controls=len(ctrl),nights=len(pairs),
          other_ge=int((pairs.excess_b>=v['corrected']).sum()),
          other_abs_z_ge=int(((pairs.excess_b/pairs.sigma_b).abs()>=abs(v['z'])).sum()),
          rho=spearmanr(pairs.excess_a,pairs.excess_b).statistic)
    print(result)
    save(pd.DataFrame([result]),'resolved.csv')

if __name__=='__main__': run()
