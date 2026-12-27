"""Public two-arcsecond ZTF cones at the two frozen positions."""
from retrieve import ROOT, SCR, requests, hashlib, pd, time

URL='https://irsa.ipac.caltech.edu/cgi-bin/ZTF/nph_light_curves'
SITES={'central':(8.762529520044,58.13641886624),'neighbor':(8.76423120157,58.13966393775)}
SID=424977122639659648


def main():
    rows=[]
    for name,(ra,dec) in SITES.items():
        p=SCR/(name+'.csv')
        params=dict(CIRCLE=f'{ra} {dec} {2/3600:.9f}',TIME='58100 61200',FORMAT='csv')
        url=requests.Request('GET',URL,params=params).prepare().url
        if not p.exists():
            for i in range(3):
                try:
                    r=requests.get(url,timeout=140)
                    r.raise_for_status()
                    assert b'mjd' in r.content[:500]
                    p.write_bytes(r.content)
                    break
                except requests.RequestException:
                    if i==2:
                        raise
                    time.sleep(8)
        rows.append(dict(site=name,url=url,sha256=hashlib.sha256(p.read_bytes()).hexdigest()))
        print(name,len(pd.read_csv(p)),flush=True)
    pd.DataFrame(rows).to_csv(ROOT/'requests.csv',index=False)


if __name__=='__main__':
    main()
