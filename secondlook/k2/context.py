"""Look up independent K2 classifications for the J rows with Gaia matches."""
import pandas as pd
import requests
from archive import ROOT,SCR,request

URLS = {
'arc':'https://exoplanetarchive.ipac.caltech.edu/TAP/sync?query=select+epic_hostname,pl_name,ra,dec,disposition,pl_orbper,pl_tranmid,pl_refname+from+k2pandc&format=csv',
'var2':'https://mast.stsci.edu/api/v0.1/Download/file?uri=mast:HLSP/k2varcat/hlsp_k2varcat_k2_lightcurve_c00-c04_kepler_v2_catalog.csv',
'zm':'https://zenodo.org/api/records/10998726'}


def main():
    import json
    for name,url in URLS.items():
        dest = SCR/name
        if not dest.exists():
            r = requests.get(url,timeout=100)
            r.raise_for_status()
            dest.write_bytes(r.content)
    k = pd.read_csv(ROOT/'k2.csv.gz')
    p = pd.read_csv(ROOT/'pairs.csv')
    g = pd.read_csv(ROOT/'gaia.csv')
    n = pd.read_csv(SCR/'arc')
    a = pd.read_csv(SCR/'var2',skiprows=1,names=['epicid','campaign','class','dscut','ea','eb','gdor',
        'noise','other','rrab','anomaly'],skipinitialspace=True)
    links = json.loads((SCR/'zm').read_text())['files']
    both = p[(p.north==0)&p.pred]
    j = both[both.training_label=='J'].merge(k,on=['epicid','rowid','roll','training_label'])
    j = j.merge(g[['source_id','ra','dec','frequency','global_ranking']],on='source_id',suffixes=['','_gaia'])
    j = j.merge(a[['epicid','campaign','class','ea','eb']],how='left',on=['epicid','campaign'],validate='m:1')
    ids = ','.join(map(str,j.source_id.unique()))
    query = ('SELECT g.source_id,g.ra,g.dec,e.frequency,e.reference_time,e.derived_primary_ecl_phase '
             'FROM gaiadr3.gaia_source as g LEFT OUTER JOIN gaiadr3.vari_eclipsing_binary as e '
             'on g.source_id=e.source_id WHERE g.source_id IN ('+ids+')')
    earlier = request(('earlier',query))
    earlier.sort_values('source_id').to_csv(ROOT/'dr3.csv',index=False)
    extra = []
    for r in j.itertuples():
        other = both[(both.rowid!=r.rowid)&(both.source_id==r.source_id)]
        exo = n[n.epic_hostname==f'EPIC {r.epicid}']
        extra.append(dict(epicid=r.epicid,rowid=r.rowid,
            same_clock=' '.join(f'{a.epicid}({a.training_label})' for a in other.itertuples()),
            nasa=' | '.join(f'{a.pl_name} {a.disposition} {a.pl_orbper}' for a in exo.itertuples()),
            lehmann=' '.join(f['key'] for f in links if str(r.epicid) in f['key'])))
    out = j.merge(pd.DataFrame(extra),on=['epicid','rowid'])
    out.to_csv(ROOT/'context.csv',index=False)
    print(out[['epicid','roll','arcsec','tce_period','class','same_clock','nasa','lehmann']].round(5).to_string(index=False))


if __name__=='__main__':
    main()
