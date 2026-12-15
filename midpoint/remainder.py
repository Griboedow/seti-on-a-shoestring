"""Separate follow-up of the two training passes below the top-16 cutoff."""
from run import ROOT,verify,pd,light,name,hashlib,save,validate

if __name__=='__main__':
    verify()
    d=pd.read_csv(ROOT/'ranking.csv')
    chosen=pd.read_csv(ROOT/'predictions.csv')
    others=d[d.gate&~d.tic.isin(chosen.tic)]
    assert set(others.tic)=={449817102,402296261}
    assert not others.tic.isin(pd.read_csv(ROOT/'controls.csv').tic).any()
    rows=[]
    for r in others.itertuples():
        assert hashlib.sha256(name(r.tic,r.sector)[0].read_bytes()).hexdigest()==r.sha256
        t,y,_=light(r,True)
        rows.append(validate(t,y,r))
    out=pd.DataFrame(rows)
    save(out,'remainder.csv')
    print(out.reindex(columns=['tic','outer_joint','inner_joint','passed']).to_string(index=False))
    verify()
