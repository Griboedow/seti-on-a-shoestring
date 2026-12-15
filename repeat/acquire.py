"""Fetch only the 73 different nights specified in the published manifest."""
from sample_repeat import *
import sys,time,json,requests
from datetime import datetime,timezone
sys.path.insert(0,str(DOP))
import fetch
fetch.DATA=ROOT/'scratch'/'spectra'
fetch.DATA.mkdir(exist_ok=True,parents=True)

def sequence():
    q=pd.read_csv(ROOT/'nights.csv')
    assert len(q)==73 and list(q.dp_id)==list(sample().dp_id)
    return q

def run():
    q=sequence()
    s=requests.Session()
    s.headers['User-Agent']='SETI-on-a-Shoestring/1.0 (GJ 1214 additional nights, github.com/Griboedow/seti-on-a-shoestring)'
    for rep in range(3):
        for r in q.itertuples():
            if fetch.path(r).exists():continue
            if '--campaign' in sys.argv and datetime.now(timezone.utc)>=datetime(2026,12,16,0,0,tzinfo=timezone.utc):return
            start=time.monotonic()
            try:fetch.get(s,r)
            except Exception as e:
                print(fetch.stamp(),r.dp_id,type(e).__name__,str(e)[:80],flush=True)
                time.sleep(120 if getattr(getattr(e,'response',None),'status_code',0) in (403,429,503) else 25)
            time.sleep(max(5,19-(time.monotonic()-start)))
    rows=[json.loads(fetch.path(r).with_suffix('.json').read_text()) for r in q.itertuples()]
    pd.DataFrame(rows).to_csv(ROOT/'manifest.csv',index=False,lineterminator='\n')
    print('Complete',len(rows),flush=True)

if __name__=='__main__':run()
