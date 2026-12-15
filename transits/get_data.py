from pathlib import Path
import gzip, requests, hashlib, json
from concurrent.futures import ThreadPoolExecutor
base = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv"
queries = {
    "events.tsv.gz": (base, {"-source": "J/ApJS/225/9/table3","-out.max":"unlimited", "-out":"KOI,N,tn,O-C,e_O-C,TDV,e_TDV,TPV,e_TPV,Out,Over","e_TPV":">0"}),
    "timing.tsv.gz": (base, {"-source":"J/ApJS/225/9/table2","-out.max":"unlimited","-out":"KIC,KOI,Nt,Per,Dur,Depth,SNR,SRatio"}),
    "koi.csv.gz": ("https://exoplanetarchive.ipac.caltech.edu/TAP/sync", {"query":"select kepid,kepoi_name,kepler_name,koi_disposition,koi_pdisposition,koi_period,koi_duration,koi_depth,koi_impact,koi_srad,koi_smass,koi_time0bk,koi_model_snr,ra,dec from cumulative","format":"csv"}),
}
def get(item):
    path,(url,params)=item
    resp=requests.get(url, params=params, timeout=120)
    resp.raise_for_status()
    payload=resp.content
    assert len(payload)>90000 and b"#ERROR" not in payload and b"<html" not in payload[:500], (resp.url,len(payload),payload[:300])
    print(path,resp.url,len(payload),payload[-160:])
    with gzip.open(path,"wb") as file:file.write(payload)
    return dict(file=path,url=resp.url,source_time=resp.headers.get("Date"),sha256_uncompressed=hashlib.sha256(payload).hexdigest())
if __name__=="__main__":
    with ThreadPoolExecutor(3) as pool:
        manifest=list(pool.map(get, queries.items()))
    Path("manifest.json").write_text(json.dumps(manifest,indent=2))
