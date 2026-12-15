from pathlib import Path
import requests,io,pandas as pd,hashlib,json,gzip
from urllib3.util.retry import Retry
from requests.adapters import HTTPAdapter
URL="https://vizier.cfa.harvard.edu/viz-bin/asu-tsv"
def session():
    s=requests.Session()
    s.mount("https://",HTTPAdapter(max_retries=Retry(total=4,backoff_factor=1,status_forcelist=[429,500,502,503,504])))
    return s
def get_cds(table,params=None):
    q={"-source":table,"-out.max":"unlimited"}
    if params is not None:q.update(params)
    r=session().get(URL,params=q,timeout=40)
    r.raise_for_status()
    assert "#INFO\tError=" not in r.text
    return r
def parse(body):
    rows=[line for line in body.splitlines() if line.strip() and not line.startswith("#")]
    d=pd.read_csv(io.StringIO("\n".join(rows)),sep="\t",skipinitialspace=True,skiprows=[1,2])
    if 'Name' in d.columns:d['Name']=d.Name.str.strip()
    return d
def source_data():
    manifest=[]
    for table in ["stars","table3"]:
        r=get_cds("J/A+A/698/A180/"+table,{"-out.all":""})
        manifest.append(dict(dataset=table,url=r.url,date=r.headers.get("Date"),sha256=hashlib.sha256(r.content).hexdigest()))
        Path(table+".tsv.gz").write_bytes(gzip.compress(r.content))
    Path("source.json").write_text(json.dumps(manifest,indent=2))
def sample():
    stars,events=[parse(gzip.open(name+".tsv.gz","rt").read()) for name in ("stars","table3")]
    events["sector"]=events.Sector.str[1:].astype(int)
    early=events[events.sector<=26].groupby("Name").agg(early=("Flare","sum"),n_early=("Flare","size"))
    late=events[events.sector>=27].groupby("Name").agg(n_late=("Flare","size"))
    eligible=early.join(late,how="inner").join(stars.set_index("Name")).sort_values("early",ascending=False)
    return eligible,events
if __name__=="__main__":
    source_data()
    table,events=sample()
    print(len(events),len(table),events.sector.min(),events.sector.max())
    print(table.head(35).to_string())
    for name in table.head(25).index:
        print(name,events[events.Name==name].sector.to_list())
