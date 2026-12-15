"""Reproduce the two unflagged outliers' SIMBAD and literature checks."""
import pandas as pd
from followup import cached,BASE

def run():
    query=("SELECT i.id,r.bibcode,r.title FROM ident AS i JOIN has_ref AS h ON i.oidref=h.oidref "
           "JOIN ref AS r ON h.oidbibref=r.oidbib WHERE i.id IN "
           "('Gaia DR3 6447718467987494784','Gaia DR3 6790307118467895040')")
    p=cached('refs_first.csv','https://simbad.cfa.harvard.edu/simbad/sim-tap/sync',
             dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=query))
    print(pd.read_csv(p).to_string(index=False))
    # Look up the two relevant SIMBAD references at TYC 8784-1182-1's J2000 position.
    for src in ['J/ApJS/225/15','J/MNRAS/463/2125']:
        p=cached('lit_'+src.replace('/','_')+'.tsv',BASE,
                 {'-source':src,'-c':'301.653841 -57.155954','-c.rs':8,
                  '-out.all':'','-out.add':'_r','-out.max':12})
        for line in p.read_text(encoding='utf-8').splitlines():
            if line.startswith('#Name') or '8784-1182-1' in line:
                print(line)

if __name__=='__main__':
    run()
