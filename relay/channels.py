"""Repeat all ten forecasts on detector diagnostics with the same offsets and masks."""
from model import ROOT, PLANETS, Total, load, residual, corners, orbit, visible, pd, np

FIELDS=['PDCSAP_FLUX','SAP_FLUX','SAP_BKG','MOM_CENTR1','MOM_CENTR2','POS_CORR1','POS_CORR2']

def main():
    cat={p.kepoi_name:p for p in PLANETS.itertuples()}
    out=[]
    for r in pd.read_csv(ROOT/'checked.csv').itertuples():
        a,b=cat[r.src],cat[r.dst]
        runs={k:Total() for k in FIELDS}
        for q in load(r.kic,'late'):
            w=visible(orbit(q.t,a),orbit(q.t,b),b.r_R)
            for key,run in runs.items():
                f,_=residual(q,key)
                comp,_=corners(q.t,f,a.koi_period,b.koi_period)
                run.add(q,w,comp)
        for key,run in runs.items():
            row,z=run.finish()
            if key=='PDCSAP_FLUX':
                assert abs(row['z']-r.z)<1e-8 and row['rank']==r.rank
            row.update(kic=r.kic,source=r.source,receiver=r.receiver,field=key)
            # Signed directions for centroid excursions are arbitrary.
            if row['eligible']:
                row['two_sided_rank']=np.mean(abs(z)>=abs(z[0])-1e-10)
            out.append(row)
    data=pd.DataFrame(out)
    data.to_csv(ROOT/'channels.csv',index=False,float_format='%.10g')
    print(data.pivot(index='source',columns='field',values='rank').round(4).to_string())

if __name__=='__main__':main()
