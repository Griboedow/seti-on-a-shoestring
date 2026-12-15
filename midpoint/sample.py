"""Choose one qualifying QLP sector per ASAS-SN binary in date order."""
from retrieve import ROOT,SCR,STEP,pd,np,json,save,sys
from eclipse import time_at

def sample(stop=93):
    d=pd.read_csv(SCR/'rowan.csv')
    b=abs(np.cos(np.deg2rad(d.i)))
    h=time_at(d.rsum,d.Per,b)/STEP
    keep=np.ones(len(d),bool)
    counts=dict(catalogue=len(d))
    for label,cut in [('period',d.Per.between(1.,5.5)),('eccentricity',d.e<=.03),
           ('separation',d.rsum.between(.09,.50)),('impact',b<.60*d.rsum),
           ('duration',h>=28.),('rotation',~d.RotFlag),('bright',d.Gmag<14),('fit',d.Chi2<5)]:
        keep&=cut
        counts[label]=int(keep.sum())
    q=d.loc[keep,['recno','ASASSN','Per','rsum','e','Omega','i','Gmag','Chi2']].copy()
    q['half_exposures']=h[keep]
    files=[SCR/'matches'/f's{j:04d}.csv' for j in range(56,stop+1)]
    sky=pd.concat([pd.read_csv(x) for x in files],ignore_index=True)
    links=sky.loc[sky.sep_arcsec<=3].copy()
    dup=links.duplicated(['sector','recno'],keep=False)|links.duplicated(['sector','TIC'],keep=False)
    ok=links[(~dup)&(links.other_arcsec>21.)].sort_values(['sector','TIC'])
    counts['matched']=int(q.recno.isin(links.recno).sum())
    r=ok.drop_duplicates('recno').merge(q,validate='one_to_one')
    r=r.sort_values(['sector','TIC']).drop_duplicates('TIC').rename(columns={'TIC':'tic'})
    assert r.tic.is_unique and r.ASASSN.is_unique
    counts['targets']=len(r)
    print(counts,flush=True)
    return r[['tic','sector','ASASSN','Per','rsum','e','Omega','i','Gmag','Chi2','half_exposures',
              'sep_arcsec','other_arcsec','n_other_63','n_other_105']],counts

if __name__=='__main__':
    data,counts=sample()
    save(data,'targets.csv')
    (ROOT/'counts.json').write_text(json.dumps(counts,indent=2)+'\n')
