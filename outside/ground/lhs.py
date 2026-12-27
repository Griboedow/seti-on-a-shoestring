"""Fixed-phase prediction and conditional trial sensitivity for LHS 1817."""
import numpy as np
import pandas as pd
from ground import ROOT, PROJECT, observations


def clocks():
    row = pd.read_csv(PROJECT/"epoch/fits.csv").query(
        "mode=='joint' and band=='rv' and not elliptic").iloc[0]
    trials = pd.read_csv(PROJECT/"pair/clock/clocks.csv").query(
        "family=='orbit' or (family=='annual' and offset==-2)")
    first = pd.read_csv(PROJECT/"floor/target.csv").sort_values("mjd").iloc[0]
    turn = (first.mjd+2400000.5-row.epoch)/row.period
    origin = row.epoch+(round(turn-first.phase)+first.phase)*row.period
    assert abs(origin-first.mjd-2400000.5)<.01
    return row,trials,origin


def design(d,offset):
    row,trials,origin = clocks()
    t = d.bjd.to_numpy()+offset/86400
    o,a = [2*np.pi*f*(t-origin)-p for f,p in zip(trials.frequency,trials.peak_rad)]
    double = 4*np.pi*(t-row.epoch)/row.period
    wave = np.stack([o,a,double],axis=1)
    z = pd.DataFrame(np.c_[np.cos(wave),np.sin(wave),np.log(d.flux)])
    # Camera bc in Hawaii, observing night identified by UTC date.
    z["night"] = np.floor(d.hjd.to_numpy()-.5)
    z = z.groupby("night").mean()
    z["year"] = pd.to_datetime(z.index+.5,unit='D',origin='julian').year
    z = z.groupby("year").filter(lambda g:len(g)>=5)
    block = np.unique((z.index-2400000)//60,return_inverse=True)[1]
    # Explicit year intercepts refit after every block deletion.
    x = np.c_[z.iloc[:,:6],pd.get_dummies(z.year,dtype=float)]
    y = z[6].to_numpy()
    maps = []
    assert len(y)>=40 and block.max()+1>=6
    for omit in range(-1,block.max()+1):
        keep = (block!=omit)
        a = x*keep[:,None]
        assert np.linalg.matrix_rank(a)==x.shape[1]
        maps.append(np.linalg.pinv(a)[:3])
    return x,y,block,np.stack(maps)


def summarize(b):
    point = b[0]
    dev = b[1:]-b[1:].mean(axis=0)
    se = np.sqrt(np.sum(dev**2,axis=0)*(len(dev)-1)/len(dev))
    low = np.min(b[1:],axis=0)
    return point,se,low,(point>2*se)&(low>0)


def run():
    d = observations("lhs",91.3751525,60.8194011)
    assert set(d.camera)=={"bc"}
    print("V records, detections, V median",len(d),d.usable.sum(),d.mag.median())
    d = d[d.usable]
    rows = []
    for offset in [-200,200,0]:
        x,y,block,m = design(d,offset)
        maps = np.concatenate([m,m[:,0:1]-m[:,1:2]],axis=1)
        point,se,low,ok = summarize(maps@y)
        for i,k in enumerate(["orbit","seasonal","double","difference"]):
            rows.append((offset,k,point[i],se[i],low[i]))
        print("Seconds,nights,blocks",offset,len(y),block.max()+1,point,se,low)
    pd.DataFrame(rows,columns=["seconds","wave","log_flux","block_se","lowest_deletion"]
                 ).to_csv(ROOT/"waves.csv",index=False,float_format="%.9f")
    residual = y-x@np.linalg.lstsq(x,y,rcond=None)[0]
    print("Residual MAD",1.4826*np.median(np.abs(residual-np.median(residual))))
    rng = np.random.default_rng(1817)
    noise = residual[:,None]*rng.choice([-1,1],(block.max()+1,2048))[block]
    rows = []
    # Matrix maps are evaluated directly for every omission.
    response = maps@noise
    for orbit,seasonal in [(0,0),(.006,0),(.012,0),(0,.006)]:
        signal = x[:,:3]@np.array([orbit,seasonal,-.005])
        b = response+(maps@signal)[:,:,None]
        assert np.allclose(b[:,:,0],maps@(noise[:,0]+signal))
        ok = summarize(b)[-1]
        n = (ok[0]&ok[3]).sum()
        print("Injected, recovered",orbit,seasonal,n)
        rows.append((orbit,seasonal,n,2048))
    pd.DataFrame(rows,columns=["orbital","seasonal","passed","draws"]).to_csv(
        ROOT/"injections.csv",index=False)


if __name__=="__main__":
    run()
