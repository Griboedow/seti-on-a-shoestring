"""Rebuild 2010 phases and evaluate every trial through pairwise differences."""
from pathlib import Path
import numpy as np
import pandas as pd

HERE=Path(__file__).resolve().parent
PROJECT=HERE.parents[1]
fits=pd.read_csv(HERE/"results.csv")
scores=pd.read_csv(HERE/"scores.csv")
deletions=pd.read_csv(HERE/"deletions.csv")
archive=pd.read_csv(PROJECT/"binary/phase_inputs.csv")
records=pd.read_csv(HERE/"templates.csv")
bands=["orbit","seasonal"]


def early_phases():
    w=pd.read_csv(PROJECT/"floor/target.csv").query("run!='neo'").sort_values("mjd")
    c=pd.read_csv(PROJECT/"epoch/fits.csv").query(
        "mode=='joint' and band=='rv' and not elliptic").iloc[0]
    assert len(w)==27
    turns=(w.mjd+2400000.5-c.epoch)/c.period
    t=(np.rint(turns-w.phase)+w.phase)*c.period
    terms=[]
    for f in [1/c.period,1/c.period-2/365.25]:
        x=2*np.pi*f*(t-t.iloc[0])
        M=np.c_[w.run=="four",w.run=="three",np.cos(x),np.sin(x)]
        normal=M.T*w.w.to_numpy()
        b=np.linalg.solve(normal@M,normal@w.y.to_numpy())
        angle=np.arctan2(b[3],b[2])
        time=archive.bjd.to_numpy()-c.epoch-t.iloc[0]
        terms.append(np.cos(2*np.pi*f*time-angle))
    return np.array(terms).T


def compare(det,mode):
    d=records[(records.det==det)&(records["mode"]==mode)].copy().reset_index(drop=True)
    data=archive.set_index("key").loc[d.key].reset_index(drop=True)
    np.testing.assert_allclose(data[bands],d[bands],atol=1.e-8)
    if mode=="channel":
        from_archive=archive[archive.det==det]
        assert set(d.key)==set(from_archive[from_archive.duplicated(["season","channel"],False)].key)
    else:
        assert d.groupby("cell").size().eq(2).all() and not d.key.duplicated().any()
        assert d.groupby("cell").wave.apply(lambda z:z.max()-z.min()).max()<=.005
    cell=d.cell.to_numpy()
    a,b=np.where(np.triu(cell[:,None]==cell[None,:],1))
    # For each cell with m retained values, its centered sum of squares is
    # the sum of all unordered squared pair differences divided by m.
    visits,j=np.unique(d.visit,return_inverse=True)
    masks=[np.ones(len(d),bool)]+[d.season.to_numpy()==s for s in range(3)]
    masks.extend([d.visit.to_numpy()!=v for v in visits])
    weights=[]
    for keep in masks:
        count=np.bincount(cell[keep],minlength=cell.max()+1)
        weights.append((keep[a]&keep[b])/np.maximum(count[cell[a]],1))
    weights=np.array(weights)
    signs=np.random.default_rng(1817).choice([-1.,1.],size=(len(visits),2048))[j]
    for amp in [.0062,.057]:
        mod=np.log(1+amp*data[bands].to_numpy())
        pred=mod[a]-mod[b]
        for star,z in [("star",np.log(data.star_mJy)),("west",np.log(data.west_mJy)),
                       ("ratio",np.log(data.star_mJy)-np.log(data.west_mJy))]:
            def part(frame):
                return frame[(frame.det==det)&(frame["mode"]==mode)&
                             (frame.source==star)&(frame.amplitude==amp)]
            y=z.to_numpy()-z.groupby(cell).transform("mean").to_numpy()
            ysign=signs*y[:,None]
            null=ysign[a]-ysign[b]
            ypair=np.column_stack([y[a]-y[b],null,null+pred[:,0,None],null+pred[:,1,None]])
            zero=weights@np.square(ypair)
            s=[zero-weights@np.square(ypair-u[:,None]) for u in pred.T]
            for i,name in enumerate(bands):
                p=part(scores).query("clock==@name")
                np.testing.assert_allclose(zero[:4,0],p.sse_zero,atol=2e-10)
                np.testing.assert_allclose(s[i][:4,0],p.improvement,atol=2e-10)
                if mode=="tight":
                    assert part(fits).empty
                    continue
                q=part(deletions).query("clock==@name").sort_values("omit")
                np.testing.assert_array_equal(q.omit,visits)
                np.testing.assert_allclose(s[i][4:,0],q.improvement,atol=2e-10)
                above=(s[i]>0)&(s[i]>s[1-i])
                good=above[0]&above[4:].all(axis=0)&((s[i][1:4]>0).sum(axis=0)>=2)
                r=part(fits).query("clock==@name").iloc[0]
                counts=good[1:].reshape(3,-1).sum(axis=1)
                assert r.observed==good[0]
                assert (r.null,r.own,r.rival)==(counts[0],counts[i+1],counts[2-i])
                assert r.sensitive==(r.own>=.8*2048 and max(r.null,r.rival)<=.05*2048)
                assert r.passes==(r.sensitive and r.observed)


if __name__=="__main__":
    archive[bands]=early_phases()
    for det in [5,6]:
        for mode in ["channel","tight"]:
            compare(det,mode)
    pairs=pd.read_csv(HERE/"d6.csv")
    observations=archive.set_index("key")
    for p in pairs.itertuples():
        a,b=observations.loc[p.first],observations.loc[p.last]
        assert a.season==b.season and a.channel==b.channel and a.bjd<b.bjd
        np.testing.assert_allclose(p.star,100*np.log(b.star_mJy/a.star_mJy))
        np.testing.assert_allclose(p.west,100*np.log(b.west_mJy/a.west_mJy))
        np.testing.assert_allclose(p.delta_microns,b.wave-a.wave)
    print("2010 peaks, control scores, visit deletions and injections verified by pair differences")
