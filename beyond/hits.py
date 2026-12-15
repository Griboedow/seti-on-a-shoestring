"""Catalogue test away from reserved data, including stars observed only as references."""
from align import ROOT,SCR,sky,np,pd,sys,json,save,HI,C
import screen

def width(error):
    return int(np.ceil(3.*max(error,.75)*HI/C))

def evaluate(rays,geo,refs,log,f,d,z,reserve):
    tested=[]
    for r in rays.itertuples():
        if r.scan in reserve:continue
        row=geo.loc[r.scan]
        js=[j for j in refs[r.scan] if j not in reserve]
        if len(js)<2:continue
        off=screen.reference_values(log,f,js)
        part=slice(row.start,row.stop)
        ii=np.flatnonzero(abs(f[part]-r.hz)<=row.B*width(r.rv_err))+row.start
        sel=ii[(abs(d[ii]-r.drift)<=.02)&(abs(d[ii])>=.01)]
        dist=screen.nearest(off,f[sel].astype(float))
        tested.append(dict(scan=r.scan,hip=r.hip,receiver=r.receiver,references=len(js),in_window=len(ii),
            drift_match=len(sel),isolated=int((dist>600).sum())))
        for j,delta in zip(sel,dist):
            yield dict(scan=r.scan,hip=r.hip,receiver=r.receiver,row=int(j),hz=f[j],drift=d[j],
                snr=z[j],frequency_error=f[j]-r.hz,drift_error=d[j]-r.drift,nearest_off_hz=delta)
    save(pd.DataFrame(tested),'screen.csv')

def run():
    reserve=set(pd.read_csv(ROOT/'archive.csv').scan)
    geo,refs=screen.geometry()
    log=sky.scans()
    reserve=set(log.index[log.mjd.isin(log.loc[list(reserve),'mjd'])])
    f,d,z=screen.archive(log)
    rays=pd.read_csv(ROOT/'rays.csv')
    rows=list(evaluate(rays,geo,refs,log,f,d,z,reserve))
    if rows:save(pd.DataFrame(rows),'matches.csv')
    table=pd.read_csv(ROOT/'screen.csv')
    assert set(table.scan).isdisjoint(reserve)
    print(len(table),table.hip.nunique(),table[['in_window','drift_match','isolated']].sum().to_dict())

if __name__=='__main__':run()
