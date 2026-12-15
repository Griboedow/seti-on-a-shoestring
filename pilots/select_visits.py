"""Schedule the stellar and instrumental comparisons from HEASARC metadata."""
from catalogue import ROOT,SCR,pointings,visit_list,np,pd
from astropy.time import Time
EXCLUDE=['SGR_0501+4516','HZ43','Sirius','AE_Aqr','EX_Hya']

def schedule():
    path=SCR/'all_targets.csv'
    if not path.exists():visit_list()
    d=pd.read_csv(path,dtype={'obsid':str})
    d=d[~d.name.isin(EXCLUDE)&~d.subject_category.isin(['SOLAR SYSTEM OBJECTS','ACTIVE GALAXIES AND QUASARS'])]
    result=[]
    for source,v in d.groupby('source'):
        if len(v)<4 or v.time.max()-v.time.min()<7:continue
        v=v.sort_values(['time','obsid']).copy()
        v['split']=np.where(np.arange(len(v))<len(v)//2,'early','late')
        result.append(v)
    a=pd.concat(result,ignore_index=True)
    b=pointings()
    bg=b[b.name.str.fullmatch('BKGD_RXTE_[1-8]')].copy()
    rel=[]
    for name,q in bg.groupby('name'):
        q=q.sort_values(['time','obsid'])
        rel.append(q.iloc[np.linspace(0,len(q)-1,56).round().astype(int)])
    comp=pd.concat(rel,ignore_index=True)
    comp['split']='blank'
    comp['source']=-comp.name.str[-1].astype(int)
    cols=['source','name','obsid','time','end_time','exposure','split']
    x=pd.concat([a[cols],comp[cols]],ignore_index=True)
    assert x.obsid.is_unique
    x['month']=[v.strftime('%Y_%m') for v in Time(x.time.to_numpy(),format='mjd').datetime]
    x['drop_mpu1']=(x.time<Time('2019-07-24').mjd)&(x.end_time>=Time('2019-07-08').mjd)
    x.to_csv(ROOT/'visits.csv',index=False)
    targets=a.groupby('source',as_index=False).agg(name=('name','first'),obs=('obsid','size'),
        separation=('target_sep','median'),distance_pc=('distance','median'),span=('time',lambda y:y.max()-y.min()),
        seconds=('exposure','sum'))
    targets.to_csv(ROOT/'targets.csv',index=False,float_format='%.9g')
    print(x.groupby('split').agg(stars=('source','nunique'),visits=('obsid','size'),seconds=('exposure','sum')))
if __name__=='__main__':schedule()
