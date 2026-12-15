"""Acquire TESS photometry for three predetermined follow-up fields."""
from pathlib import Path
import pandas as pd,json
from targets import locate,session
from get_data import acquire
from concurrent.futures import ThreadPoolExecutor

FOLLOW={"Proxima Centauri":[-92,92],"V* AP Col":[42],"SCR J0740-4257":[62]}
COORDS={"Proxima Centauri":(217.392,-62.676),"V* AP Col":(91.21725,-34.5599),"SCR J0740-4257":(115.049,-42.96117)}
def locate_products():
    available=pd.read_csv("products.csv")
    extra=[]
    queries=[]
    for name in FOLLOW:
        a,b=COORDS[name]
        r=session().get("https://mast.stsci.edu/tesscut/api/v0.1/sector",params={"ra":a,"dec":b},timeout=30)
        r.raise_for_status()
        queries.append(dict(name=name,url=r.url,response=r.json()))
        id=int(available.loc[available.Name==name,"archive_tic"].iloc[0])
        for item in r.json()["results"]:
            if 76<int(item["sector"])<=109:
                extra.append(dict(Name=name,TIC=id,sector=int(item["sector"]),half="new"))
    Path("footprints.json").write_text(json.dumps(queries,indent=2))
    with ThreadPoolExecutor(3) as pool:
        out=pd.DataFrame(list(pool.map(locate,extra)))
    out.to_csv("additional_products.csv",index=False)
    return out

if __name__=="__main__":
    extra=locate_products()
    print(extra[["Name","sector","archive_tic"]],flush=True)
    extra=pd.read_csv("additional_products.csv")
    print("Available 2 min",extra.groupby("Name").url.count(),"20 s",extra.groupby("Name").fast_url.count(),flush=True)
    slow=acquire(extra)
    slow.to_csv("additional_manifest.csv",index=False)
    orig=pd.read_csv("products.csv")
    selected=orig.loc[orig.Name.isin(FOLLOW)&orig.fast_url.notna()]
    fast=acquire(selected,cad=20,workers=2)
    fast.to_csv("fast_manifest.csv",index=False)
