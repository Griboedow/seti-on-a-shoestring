"""Retry gaps after the main sequential download has passed them."""
from fetch import *

def restore():
    s=requests.Session()
    s.headers['User-Agent']='SETI-on-a-Shoestring/1.0 (public HARPS analysis, github.com/Griboedow/seti-on-a-shoestring)'
    q=pd.read_csv(ROOT/'selection.csv')
    rows=list(q.itertuples())
    ready=[i for i,r in enumerate(rows) if path(r).exists()]
    if not ready or max(ready)>=len(rows)-5:return
    for r in rows[:max(ready)-3]:
        if path(r).exists():continue
        print(stamp(),'resuming',r.dp_id,flush=True)
        try:get(s,r)
        except Exception as e:
            print(stamp(),'ERROR',r.dp_id,type(e).__name__,str(e)[:110],flush=True)
            if isinstance(e,requests.HTTPError) and e.response.status_code in (403,429,503):return
        time.sleep(45)
if __name__=='__main__':restore()
