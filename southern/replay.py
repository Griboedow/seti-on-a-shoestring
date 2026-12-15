"""Replay the two downloads outside the original acquisition window."""
from download import ROOT,SCR,pd,sys,pairs,get,json,time

def replay(split):
    if split=="late":
        assert (ROOT/"early.csv").exists()
    source=pairs().set_index("key")
    masks=pd.read_csv(ROOT/"forecast.csv")
    records=[]
    for r in masks[masks.split==split].itertuples():
        p=SCR/f"{r.key}_{r.band}.npz"
        if not p.exists():
            get(r,source.loc[r.key].to_dict())
            time.sleep(16)
        records.append(json.loads(p.with_suffix(".json").read_text()))
    saved=pd.read_csv(ROOT/f"manifest_{split}.csv")
    assert [r["sha256"] for r in records]==saved.sha256.tolist()
    print("Verified",len(records),"extractions in",split)

if __name__=="__main__":replay("late" if "--late" in sys.argv else "early")
