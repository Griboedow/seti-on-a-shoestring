"""Reproduce the metadata audit and attribution links. No measurements."""
import json
import sys
import requests
from parkes import CACHE,TAP,FIELDS,read,write,index,DAP

ATOA="https://atoavo.atnf.csiro.au/tap/sync"
OLD="SELECT TOP 300 * FROM ivoa.obscore WHERE s_ra BETWEEN 251.1 AND 251.3 AND s_dec BETWEEN -46.08 AND -45.89 AND t_min BETWEEN 53249 AND 53279"
CONE="SELECT TOP 30000 "+FIELDS+" FROM psrda.pulsar_obs WHERE ra_angle BETWEEN 251.1 AND 251.3 AND dec_angle BETWEEN -46.08 AND -45.89 AND obstype='raw' AND (obsnchan>16384 OR (obsfreq >= 1611 AND obsfreq<1728))"


def fetch():
    CACHE.mkdir(exist_ok=True)
    for name,url,q,n in [("atoaobs.csv",ATOA,OLD,3000),("cone.csv",TAP,CONE,30000)]:
        p=CACHE/name
        if not p.exists():
            r=requests.get(url,params=dict(REQUEST="doQuery",LANG="ADQL",FORMAT="csv",MAXREC=n,QUERY=q),timeout=100)
            r.raise_for_status()
            p.write_bytes(r.content)
    for item in read("observations.csv")+read("new_observations.csv"):
        n=item["url"].split("collections/")[1].split("/")[0]
        p=CACHE/("license"+n+".json")
        if not p.exists():
            r=requests.get(DAP+n,headers={"Accept":"application/json"},timeout=100)
            r.raise_for_status()
            p.write_bytes(r.content)


def summary():
    _,p=index()
    cone={r["id"] for r in read(CACHE/"cone.csv")}
    groups=[]
    for proj,mode in sorted({(x["projid"],x["obs_mode"]) for x in p}):
        rows=[x for x in p if (x["projid"],x["obs_mode"])==(proj,mode)]
        groups.append(dict(project=proj,mode=mode,records=len(rows),
                           also_in_position_query=sum(r["id"] in cone for r in rows),
                           first=min(x["date_obs"] for x in rows),last=max(x["date_obs"] for x in rows)))
    old=[]
    for row in read(CACHE/"atoaobs.csv"):
        if row["obs_collection"]=="P470" and row["target_name"]=="J1644-4559":
            old.append({k:row[k] for k in ("id","obs_id","t_min","target_name","frequency","bandwidth",
                                         "em_xel","time_scans","access_url","md5chksum")})
    rights=[]
    for item in (read("observations.csv")+read("new_observations.csv"))[::2]:
        assert item["id"] in cone
        n=item["url"].split("collections/")[1].split("/")[0]
        d=json.loads((CACHE/("license"+n+".json")).read_bytes())
        assert d["permaLink"]==item["doi"]
        rights.append(dict(epoch=item["epoch"],collection=n,licence=d["licence"],credit=d["attributionStatement"]))
    return {"high_resolution.csv":groups,"P470.csv":old,"attribution.csv":rights}


if __name__=="__main__":
    if "--fetch" in sys.argv:
        fetch()
    for name,rows in summary().items():
        write(name,rows)
