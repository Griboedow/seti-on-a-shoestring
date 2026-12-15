"""Compare tabulated tracks and their local maxima at the native time resolution."""
from align import ROOT,SCR,sky,np,pd,save
from retrieve import loaded,digest
from score import normalize,scale

def records():
    log=sky.scans()
    blocks=pd.read_csv(ROOT.parent/'network/blocks.csv')
    chosen=pd.read_csv(ROOT/'trace_files.csv')
    target=pd.read_csv(ROOT/'matches.csv').iloc[0]
    trials=[]
    background=[]
    for r in chosen.itertuples():
        meta,f,p=loaded(r.key)
        assert meta['sha256_power']==r.sha256_power==digest(p)
        x=log.loc[r.scan]
        chunks=[]
        for block in blocks[(blocks.first_row<x.stop)&(blocks.first_row+blocks.rows>x.start)].itertuples():
            with np.load(ROOT.parent/'network/reduced'/block.block,allow_pickle=False) as data:
                assert block.record_sha256==data['sha256'].item()
                df=pd.DataFrame({k:data[k] for k in ['freq','drift','snr']})
            df.index+=int(block.first_row)
            chunks.append(df.loc[x.start:x.stop-1].copy())
        use=pd.concat(chunks)
        assert np.array_equal(use.index,np.arange(x.start,x.stop))
        use=use[(use.freq-target.hz).abs()<=180000]
        base=p/np.median(p,axis=1)[:,None]
        for offset in range(-178000,178001,2000):
            keep=abs(f-target.hz-offset)<1000.
            background.append(dict(scan=r.scan,offset_hz=offset,relative=float(np.median(base[:,keep])),
                catalogue=int((abs(use.freq-target.hz-offset)<1000.).sum())))
        controls=use[use.drift.abs().between(.03,.30)&use.snr.between(25,40)]
        norm=normalize(p.astype('f8'))
        t=(r.tstart-r.log_mjd)*86400.+r.tsamp*(np.arange(len(p))+.5)
        step=-1.e6*r.foff
        for h in controls.itertuples():
            track=h.freq+t*h.drift
            offsets=np.arange(-10.,11.)
            rng=np.random.default_rng(int(h.Index))
            null=rng.uniform(-170000.,170000.,4095)+target.hz-h.freq
            bins=(track[:,None]+np.r_[offsets,null]-f[0])/step
            j=np.floor(bins).astype(int)
            i=np.arange(len(p))[:,None]
            y=norm[i,j]*(1.+j-bins)+norm[i,j+1]*(bins-j)
            mean=np.clip(y,-8.,8.).mean(0)
            centre,s=scale(mean[len(offsets):])
            scores=(mean[:len(offsets)]-centre)/s
            best=scores.argmax()
            trials.append(dict(scan=r.scan,row=h.Index,hz=h.freq,drift=h.drift,snr=h.snr,
                z=scores[10],offset_hz=offsets[best],best=scores[best],
                positive=int((y[:,best]>0.).sum()),is_target=h.Index==target.row))
    return pd.DataFrame(trials),pd.DataFrame(background)

if __name__=='__main__':
    d,q=records()
    z=d[d.is_target].iloc[0]
    rest=d[~d.is_target]
    print(z.to_dict())
    print(len(rest),'comparisons,',int((rest.best>=z.best).sum()),'as strong. Offsets:')
    print(rest.groupby(np.sign(rest.drift)).offset_hz.describe().to_string())
    print(rest.groupby(np.sign(rest.drift)).best.describe().to_string())
    print(q[(q.scan==z.scan)&(q.offset_hz==0)].to_string(index=False))
    save(d,'offsets.csv')
    save(q,'baseline.csv')
